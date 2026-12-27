#include "openmc/simulation.h"

#include "openmc/bank.h"
#include "openmc/capi.h"
#include "openmc/collision_track.h"
#include "openmc/container_util.h"
#include "openmc/eigenvalue.h"
#include "openmc/error.h"
#include "openmc/event.h"
#include "openmc/geometry_aux.h"
#include "openmc/ifp.h"
#include "openmc/material.h"
#include "openmc/message_passing.h"
#include "openmc/nuclide.h"
#include "openmc/openmp_interface.h"
#include "openmc/output.h"
#include "openmc/particle.h"
#include "openmc/photon.h"
#include "openmc/random_lcg.h"
#include "openmc/random_ray/flat_source_domain.h"
#include "openmc/settings.h"
#include "openmc/source.h"
#include "openmc/state_point.h"
#include "openmc/tallies/derivative.h"
#include "openmc/tallies/filter.h"
#include "openmc/tallies/tally.h"
#include "openmc/tallies/trigger.h"
#include "openmc/timer.h"
#include "openmc/track_output.h"
#include "openmc/weight_windows.h"

#ifdef _OPENMP
#include <omp.h>
#endif
#include "openmc/tensor.h"

#ifdef OPENMC_MPI
#include <mpi.h>
#endif

#include <fmt/format.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <deque>
#include <filesystem>
#include <numeric>
#include <string>

namespace openmc {
namespace {
using ExecutionClock = std::chrono::steady_clock;
ExecutionClock::time_point execution_start;
double next_checkpoint {0.0};
bool external_stop {false};
bool execution_statepoint {false};
std::deque<std::filesystem::path> completed_statepoints;

bool execution_control_enabled()
{
  const auto& c = settings::execution_control;
  return !c.stop_file.empty() || c.max_walltime > 0.0 ||
         c.checkpoint_interval > 0.0 || c.keep_statepoints > 0;
}

void initialize_execution_control()
{
  external_stop = false;
  execution_statepoint = false;
  completed_statepoints.clear();
  if (!execution_control_enabled())
    return;
  if (settings::run_mode != RunMode::FIXED_SOURCE ||
      settings::solver_type != SolverType::MONTE_CARLO ||
      !settings::reduce_tallies || settings::cmfd_run ||
      settings::surf_source_write || settings::restart_run) {
    fatal_error("Execution control currently supports fixed-source Monte Carlo "
                "with batch tally reduction, without restart, CMFD or "
                "surface-source writing.");
  }
  execution_start = ExecutionClock::now();
  next_checkpoint = settings::execution_control.checkpoint_interval;
}

// Called after batch statistics and native tally triggers have been updated.
bool check_execution_control()
{
  if (!execution_control_enabled())
    return false;
  const auto& c = settings::execution_control;
  bool checkpoint = false;
  if (mpi::master) {
    const double elapsed =
      std::chrono::duration<double>(ExecutionClock::now() - execution_start)
        .count();
    bool file_stop = false;
    if (!c.stop_file.empty()) {
      std::error_code ec;
      file_stop = std::filesystem::exists(c.stop_file, ec);
      if (ec)
        fatal_error("Cannot inspect stop file: " + ec.message());
    }
    const bool time_stop = c.max_walltime > 0.0 && elapsed >= c.max_walltime;
    external_stop = file_stop || time_stop;
    if (file_stop)
      write_message("Execution control: stop file detected.", 5);
    if (time_stop)
      write_message("Execution control: wall-time limit reached.", 5);
    if (c.checkpoint_interval > 0.0 && elapsed >= next_checkpoint) {
      checkpoint = true;
      // Skip missed intervals rather than writing multiple identical files.
      next_checkpoint = elapsed + c.checkpoint_interval -
                        std::fmod(elapsed, c.checkpoint_interval);
    }
  }
#ifdef OPENMC_MPI
  MPI_Bcast(&external_stop, 1, MPI_C_BOOL, 0, mpi::intracomm);
  MPI_Bcast(&checkpoint, 1, MPI_C_BOOL, 0, mpi::intracomm);
#endif
  return external_stop || checkpoint || simulation::satisfy_triggers ||
         simulation::current_batch >= settings::n_max_batches;
}

// Publish only after the collective writer returns. Never prune before publish.
void write_execution_statepoint()
{
  namespace fs = std::filesystem;
  const int width = std::to_string(settings::n_max_batches).size();
  const std::string filename = fmt::format("{0}statepoint.{1:0{2}}.h5",
    settings::path_output, simulation::current_batch, width);
  const std::string temporary =
    (fs::path(filename).parent_path() /
      ("." + fs::path(filename).filename().string() + ".partial.h5"))
      .string();
  if (mpi::master) {
    std::error_code ec;
    const bool exists = fs::exists(filename, ec);
    if (ec || exists)
      fatal_error(
        "Execution control requires a new statepoint path: " + filename);
    const bool partial_exists = fs::exists(temporary, ec);
    if (ec || partial_exists)
      fatal_error(
        "Execution control requires a new temporary path: " + temporary);
  }
#ifdef OPENMC_MPI
  MPI_Barrier(mpi::intracomm);
#endif
  bool write_source = false; // fixed-source only in this prototype
  if (openmc_statepoint_write(temporary.c_str(), &write_source) != 0)
    fatal_error("Execution control: statepoint writing failed.");
#ifdef OPENMC_MPI
  MPI_Barrier(mpi::intracomm);
#endif
  if (mpi::master) {
    std::error_code ec;
    fs::rename(temporary, filename, ec);
    if (ec)
      fatal_error("Cannot publish statepoint: " + ec.message());
    write_message(5, "Published statepoint {}", filename);
    const int keep = settings::execution_control.keep_statepoints;
    if (keep > 0) {
      completed_statepoints.emplace_back(filename);
      while (completed_statepoints.size() > static_cast<size_t>(keep)) {
        fs::remove(completed_statepoints.front(), ec);
        if (ec) {
          warning("Cannot remove old statepoint: " + ec.message());
          break; // preserve results and retry at the next checkpoint
        }
        completed_statepoints.pop_front();
      }
    }
  }
#ifdef OPENMC_MPI
  MPI_Barrier(mpi::intracomm);
#endif
}
} // namespace
} // namespace openmc

//==============================================================================
// C API functions
//==============================================================================

// OPENMC_RUN encompasses all the main logic where iterations are performed
// over the batches, generations, and histories in a fixed source or
// k-eigenvalue calculation.

int openmc_run()
{
  openmc::simulation::time_total.start();
  openmc_simulation_init();

  // Ensure that a batch isn't executed in the case that the maximum number of
  // batches has already been run in a restart statepoint file
  int status = 0;
  if (openmc::simulation::current_batch >= openmc::settings::n_max_batches) {
    status = openmc::STATUS_EXIT_MAX_BATCH;
  }

  int err = 0;
  while (status == 0 && err == 0) {
    err = openmc_next_batch(&status);
  }

  openmc_simulation_finalize();
  openmc::simulation::time_total.stop();
  return err;
}

int openmc_simulation_init()
{
  using namespace openmc;

  // Skip if simulation has already been initialized
  if (simulation::initialized)
    return 0;

  initialize_execution_control();

  // Initialize nuclear data (energy limits, log grid)
  if (settings::run_CE) {
    initialize_data();
  }

  // Determine how much work each process should do
  calculate_work(settings::n_particles);

  // Allocate source, fission and surface source banks.
  allocate_banks();

  // Create track file if needed
  if (!settings::track_identifiers.empty() || settings::write_all_tracks) {
    open_track_file();
  }

  // If doing an event-based simulation, intialize the particle buffer
  // and event queues
  if (settings::event_based) {
    int64_t event_buffer_length =
      std::min(simulation::work_per_rank, settings::max_particles_in_flight);
    init_event_queues(event_buffer_length);
  }

  // Allocate tally results arrays if they're not allocated yet
  for (auto& t : model::tallies) {
    t->set_strides();
    t->init_results();
  }

  // Set up material nuclide index mapping
  for (auto& mat : model::materials) {
    mat->init_nuclide_index();
  }

  // Reset global variables -- this is done before loading state point (as that
  // will potentially populate k_generation and entropy)
  simulation::current_batch = 0;
  simulation::ct_current_file = 1;
  simulation::ssw_current_file = 1;
  simulation::k_generation.clear();
  simulation::entropy.clear();
  reset_source_rejection_counters();
  openmc_reset();

  // If this is a restart run, load the state point data and binary source
  // file
  if (settings::restart_run) {
    load_state_point();
    write_message("Resuming simulation...", 6);
  } else {
    // Only initialize primary source bank for eigenvalue simulations
    if (settings::run_mode == RunMode::EIGENVALUE &&
        settings::solver_type == SolverType::MONTE_CARLO) {
      initialize_source();
    }
  }

  // Display header
  if (mpi::master) {
    if (settings::run_mode == RunMode::FIXED_SOURCE) {
      if (settings::solver_type == SolverType::MONTE_CARLO) {
        header("FIXED SOURCE TRANSPORT SIMULATION", 3);
      } else if (settings::solver_type == SolverType::RANDOM_RAY) {
        header("FIXED SOURCE TRANSPORT SIMULATION (RANDOM RAY SOLVER)", 3);
      }
    } else if (settings::run_mode == RunMode::EIGENVALUE) {
      if (settings::solver_type == SolverType::MONTE_CARLO) {
        header("K EIGENVALUE SIMULATION", 3);
      } else if (settings::solver_type == SolverType::RANDOM_RAY) {
        header("K EIGENVALUE SIMULATION (RANDOM RAY SOLVER)", 3);
      }
      if (settings::verbosity >= 7)
        print_columns();
    }
  }

  // load weight windows from file
  if (!settings::weight_windows_file.empty()) {
    openmc_weight_windows_import(settings::weight_windows_file.c_str());
  }

  // Set flag indicating initialization is done
  simulation::initialized = true;
  return 0;
}

int openmc_simulation_finalize()
{
  using namespace openmc;

  // Skip if simulation was never run
  if (!simulation::initialized)
    return 0;

  // Stop active batch timer and start finalization timer
  simulation::time_active.stop();
  simulation::time_finalize.start();

  // Clear material nuclide mapping
  for (auto& mat : model::materials) {
    mat->mat_nuclide_index_.clear();
  }

  // Close track file if open
  if (!settings::track_identifiers.empty() || settings::write_all_tracks) {
    close_track_file();
  }

  // Increment total number of generations
  simulation::total_gen += simulation::current_batch * settings::gen_per_batch;

#ifdef OPENMC_MPI
  broadcast_results();
#endif

  // Write tally results to tallies.out
  if (settings::output_tallies && mpi::master)
    write_tallies();

  // If weight window generators are present in this simulation, write a
  // weight windows file. This is skipped during the forward solve of an
  // adjoint (FW-CADIS) run, where only the adjoint-derived weight windows
  // are meaningful.
  if (variance_reduction::weight_windows_generators.size() > 0 &&
      FlatSourceDomain::solve_ != RandomRaySolve::FORWARD_FOR_ADJOINT) {
    openmc_weight_windows_export();
  }

  // Deactivate all tallies
  for (auto& t : model::tallies) {
    t->active_ = false;
  }

  // Stop timers and show timing statistics
  simulation::time_finalize.stop();
  simulation::time_total.stop();

#ifdef OPENMC_MPI
  // Reduce track count across ranks for correct reporting. In shared secondary
  // bank mode, all ranks already have the global count; in non-shared mode,
  // each rank only has its own count.
  if (settings::weight_windows_on && !settings::use_shared_secondary_bank) {
    int64_t total_tracks;
    MPI_Reduce(&simulation::simulation_tracks_completed, &total_tracks, 1,
      MPI_INT64_T, MPI_SUM, 0, mpi::intracomm);
    if (mpi::master)
      simulation::simulation_tracks_completed = total_tracks;
  }
#endif

  if (mpi::master) {
    if (settings::solver_type != SolverType::RANDOM_RAY) {
      if (settings::verbosity >= 6)
        print_runtime();
      if (settings::verbosity >= 4)
        print_results();
    }
  }
  if (settings::check_overlaps)
    print_overlap_check();

  // Reset flags
  simulation::initialized = false;
  return 0;
}

int openmc_next_batch(int* status)
{
  using namespace openmc;
  using openmc::simulation::current_gen;

  // Make sure simulation has been initialized
  if (!simulation::initialized) {
    set_errmsg("Simulation has not been initialized yet.");
    return OPENMC_E_ALLOCATE;
  }

  initialize_batch();

  // =======================================================================
  // LOOP OVER GENERATIONS
  for (current_gen = 1; current_gen <= settings::gen_per_batch; ++current_gen) {

    initialize_generation();

    // Start timer for transport
    simulation::time_transport.start();

    // Transport loop
    if (settings::event_based) {
      if (settings::use_shared_secondary_bank) {
        transport_event_based_shared_secondary();
      } else {
        transport_event_based();
      }
    } else {
      if (settings::use_shared_secondary_bank) {
        transport_history_based_shared_secondary();
      } else {
        transport_history_based();
      }
    }

    // Accumulate time for transport
    simulation::time_transport.stop();

    finalize_generation();
  }

  finalize_batch();

  // Check simulation ending criteria
  if (status) {
    if (simulation::current_batch >= settings::n_max_batches) {
      *status = STATUS_EXIT_MAX_BATCH;
    } else if (simulation::satisfy_triggers) {
      *status = STATUS_EXIT_ON_TRIGGER;
    } else if (external_stop) {
      *status = STATUS_EXIT_EXTERNAL;
    } else {
      *status = STATUS_EXIT_NORMAL;
    }
  }
  return 0;
}

bool openmc_is_statepoint_batch()
{
  using namespace openmc;
  using openmc::simulation::current_gen;

  if (!simulation::initialized)
    return false;
  else
    return execution_statepoint ||
           contains(settings::statepoint_batch, simulation::current_batch);
}

namespace openmc {

//==============================================================================
// Global variables
//==============================================================================

namespace simulation {

int ct_current_file;
int current_batch;
int current_gen;
bool initialized {false};
double keff {1.0};
double keff_std;
double k_col_abs {0.0};
double k_col_tra {0.0};
double k_abs_tra {0.0};
double log_spacing;
int n_lost_particles {0};
bool need_depletion_rx {false};
int restart_batch;
bool satisfy_triggers {false};
int ssw_current_file;
int total_gen {0};
double total_weight;
int64_t work_per_rank;

const RegularMesh* entropy_mesh {nullptr};
const RegularMesh* ufs_mesh {nullptr};

TemperatureField temperature_field;

vector<double> k_generation;
vector<int64_t> work_index;

int64_t simulation_tracks_completed {0};

} // namespace simulation

namespace {

//! Collect thread-local secondary banks into the shared secondary bank in
//! sorted order.
//!
//! \param thread_banks  Secondary banks produced by each OpenMP thread
void collect_sorted_history_secondary_banks(
  vector<vector<SourceSite>>& thread_banks)
{
  // Count the total number of all secondary sites produced
  int64_t n_collected = 0;
  for (const auto& bank : thread_banks) {
    n_collected += bank.size();
  }

  // Count the expected number of progeny from per-parent progeny counts
  int64_t n_progeny = 0;
  for (int64_t count : simulation::progeny_per_particle) {
    n_progeny += count;
  }

  if (n_collected != n_progeny) {
    fatal_error("Mismatch detected between sum of all particle progeny and "
                "secondary bank size during collection.");
  }

  // Convert per-parent progeny counts to offsets into the sorted bank
  std::exclusive_scan(simulation::progeny_per_particle.begin(),
    simulation::progeny_per_particle.end(),
    simulation::progeny_per_particle.begin(), 0);

  // Allocate the shared bank once for the complete generation
  simulation::shared_secondary_bank_write.resize(0);
  simulation::shared_secondary_bank_write.extend_uninitialized(n_progeny);

  // Place each secondary according to its parent and progeny identifiers
  for (const auto& bank : thread_banks) {
    for (const auto& site : bank) {
      if (site.parent_id < 0 ||
          site.parent_id >=
            static_cast<int64_t>(simulation::progeny_per_particle.size())) {
        fatal_error(fmt::format("Invalid parent_id {} for banked site "
                                "(expected range [0, {})).",
          site.parent_id, simulation::progeny_per_particle.size()));
      }
      int64_t idx =
        simulation::progeny_per_particle[site.parent_id] + site.progeny_id;
      if (idx < 0 || idx >= n_progeny) {
        fatal_error("Mismatch detected between sum of all particle progeny and "
                    "secondary bank size during collection.");
      }
      simulation::shared_secondary_bank_write[idx] = site;
    }
  }
}

//! Collect particle-local secondary banks into the shared secondary bank.
//!
//! \param n_particles  Number of particles in the active event-based buffer
void collect_event_secondary_banks(int64_t n_particles)
{
  // Compute offsets for each particle's local secondary bank.
  vector<int64_t> offsets(n_particles);
  int64_t total = 0;
  for (int64_t i = 0; i < n_particles; ++i) {
    offsets[i] = total;
    total += simulation::particles[i].local_secondary_bank().size();
  }

  // Extend the shared bank once for all collected secondaries
  int64_t bank_offset =
    simulation::shared_secondary_bank_write.extend_uninitialized(total);

  // Copy each local bank into its assigned range and clear the local storage
#pragma omp parallel for schedule(static)
  for (int64_t i = 0; i < n_particles; ++i) {
    auto& local_bank = simulation::particles[i].local_secondary_bank();
    if (!local_bank.empty()) {
      std::copy(local_bank.cbegin(), local_bank.cend(),
        simulation::shared_secondary_bank_write.data() + bank_offset +
          offsets[i]);
      local_bank.clear();
    }
  }
}

} // namespace

//==============================================================================
// Non-member functions
//==============================================================================

void allocate_banks()
{
  if (settings::run_mode == RunMode::EIGENVALUE &&
      settings::solver_type == SolverType::MONTE_CARLO) {
    // Allocate source bank
    simulation::source_bank.resize(simulation::work_per_rank);

    // Allocate fission bank
    init_fission_bank(3 * simulation::work_per_rank);

    // Allocate IFP bank
    if (settings::ifp_on()) {
      resize_simulation_ifp_banks();
    }
  }

  if (settings::surf_source_write) {
    // Allocate surface source bank
    simulation::surf_source_bank.reserve(settings::ssw_max_particles);
  }

  if (settings::collision_track) {
    // Allocate collision track bank
    collision_track_reserve_bank();
  }
}

void initialize_batch()
{
  // Increment current batch
  ++simulation::current_batch;
  if (settings::run_mode == RunMode::FIXED_SOURCE) {
    if (settings::solver_type == SolverType::RANDOM_RAY &&
        simulation::current_batch < settings::n_inactive + 1) {
      write_message(
        6, "Simulating batch {:<4} (inactive)", simulation::current_batch);
    } else {
      write_message(6, "Simulating batch {}", simulation::current_batch);
    }
  }

  // Reset total starting particle weight used for normalizing tallies
  simulation::total_weight = 0.0;

  // Determine if this batch is the first inactive or active batch.
  bool first_inactive = false;
  bool first_active = false;
  if (!settings::restart_run) {
    first_inactive = settings::n_inactive > 0 && simulation::current_batch == 1;
    first_active = simulation::current_batch == settings::n_inactive + 1;
  } else if (simulation::current_batch == simulation::restart_batch + 1) {
    first_inactive = simulation::restart_batch < settings::n_inactive;
    first_active = !first_inactive;
  }

  // Manage active/inactive timers and activate tallies if necessary.
  if (first_inactive) {
    simulation::time_inactive.start();
  } else if (first_active) {
    simulation::time_inactive.stop();
    simulation::time_active.start();
    for (auto& t : model::tallies) {
      t->active_ = true;
    }
  }

  // Add user tallies to active tallies list
  setup_active_tallies();
}

void finalize_batch()
{
  // Reduce tallies onto master process and accumulate
  simulation::time_tallies.start();
  accumulate_tallies();
  simulation::time_tallies.stop();

  // update weight windows if needed
  for (const auto& wwg : variance_reduction::weight_windows_generators) {
    wwg->update();
  }

  // Reset global tally results
  if (simulation::current_batch <= settings::n_inactive) {
    simulation::global_tallies.fill(0.0);
    simulation::n_realizations = 0;
  }

  // Check_triggers
  if (mpi::master)
    check_triggers();
#ifdef OPENMC_MPI
  MPI_Bcast(&simulation::satisfy_triggers, 1, MPI_C_BOOL, 0, mpi::intracomm);
#endif
  if (simulation::satisfy_triggers ||
      (settings::trigger_on &&
        simulation::current_batch == settings::n_max_batches)) {
    settings::statepoint_batch.insert(simulation::current_batch);
  }

  execution_statepoint = check_execution_control();
  // Write out state point if it's been specified for this batch and is not
  // a CMFD run instance
  if ((execution_statepoint ||
        contains(settings::statepoint_batch, simulation::current_batch)) &&
      !settings::cmfd_run) {
    if (execution_control_enabled()) {
      write_execution_statepoint();
    } else if (contains(
                 settings::sourcepoint_batch, simulation::current_batch) &&
               settings::source_write && !settings::source_separate) {
      bool b = (settings::run_mode == RunMode::EIGENVALUE);
      openmc_statepoint_write(nullptr, &b);
    } else {
      bool b = false;
      openmc_statepoint_write(nullptr, &b);
    }
  }

  if (settings::run_mode == RunMode::EIGENVALUE) {
    // Write out a separate source point if it's been specified for this batch
    if (contains(settings::sourcepoint_batch, simulation::current_batch) &&
        settings::source_write && settings::source_separate) {

      // Determine width for zero padding
      int w = std::to_string(settings::n_max_batches).size();
      std::string source_point_filename = fmt::format("{0}source.{1:0{2}}",
        settings::path_output, simulation::current_batch, w);
      span<SourceSite> bankspan(simulation::source_bank);
      write_source_point(source_point_filename, bankspan,
        simulation::work_index, settings::source_mcpl_write);
    }

    // Write a continously-overwritten source point if requested.
    if (settings::source_latest) {
      auto filename = settings::path_output + "source";
      span<SourceSite> bankspan(simulation::source_bank);
      write_source_point(filename, bankspan, simulation::work_index,
        settings::source_mcpl_write);
    }
  }

  // Write out surface source if requested.
  if (settings::surf_source_write &&
      simulation::ssw_current_file <= settings::ssw_max_files) {
    bool last_batch = (simulation::current_batch == settings::n_batches);
    if (simulation::surf_source_bank.full() || last_batch) {
      // Determine appropriate filename
      auto filename = fmt::format("{}surface_source.{}", settings::path_output,
        simulation::current_batch);
      if (settings::ssw_max_files == 1 ||
          (simulation::ssw_current_file == 1 && last_batch)) {
        filename = settings::path_output + "surface_source";
      }

      // Get span of source bank and calculate parallel index vector
      auto surf_work_index = mpi::calculate_parallel_index_vector(
        simulation::surf_source_bank.size());
      span<SourceSite> surfbankspan(simulation::surf_source_bank.begin(),
        simulation::surf_source_bank.size());

      // Write surface source file
      write_source_point(
        filename, surfbankspan, surf_work_index, settings::surf_mcpl_write);

      // Reset surface source bank and increment counter
      simulation::surf_source_bank.clear();
      if (!last_batch && settings::ssw_max_files >= 1) {
        simulation::surf_source_bank.reserve(settings::ssw_max_particles);
      }
      ++simulation::ssw_current_file;
    }
  }
  // Write collision track file if requested
  if (settings::collision_track) {
    collision_track_flush_bank();
  }
}

void initialize_generation()
{
  if (settings::run_mode == RunMode::EIGENVALUE) {
    // Clear out the fission bank
    simulation::fission_bank.resize(0);

    // Count source sites if using uniform fission source weighting
    if (settings::ufs_on)
      ufs_count_sites();

    // Store current value of tracklength k
    simulation::keff_generation = simulation::global_tallies(
      GlobalTally::K_TRACKLENGTH, TallyResult::VALUE);
  }
}

void finalize_generation()
{
  auto& gt = simulation::global_tallies;

  // Update global tallies with the accumulation variables
  if (settings::run_mode == RunMode::EIGENVALUE) {
    gt(GlobalTally::K_COLLISION, TallyResult::VALUE) += global_tally_collision;
    gt(GlobalTally::K_ABSORPTION, TallyResult::VALUE) +=
      global_tally_absorption;
    gt(GlobalTally::K_TRACKLENGTH, TallyResult::VALUE) +=
      global_tally_tracklength;
  }
  gt(GlobalTally::LEAKAGE, TallyResult::VALUE) += global_tally_leakage;

  // reset tallies
  if (settings::run_mode == RunMode::EIGENVALUE) {
    global_tally_collision = 0.0;
    global_tally_absorption = 0.0;
    global_tally_tracklength = 0.0;
  }
  global_tally_leakage = 0.0;

  if (settings::run_mode == RunMode::EIGENVALUE &&
      settings::solver_type == SolverType::MONTE_CARLO) {
    // If using shared memory, stable sort the fission bank (by parent IDs)
    // so as to allow for reproducibility regardless of which order particles
    // are run in.
    sort_bank(simulation::fission_bank, true);

    // Distribute fission bank across processors evenly
    synchronize_bank();
  }

  if (settings::run_mode == RunMode::EIGENVALUE) {

    // Calculate shannon entropy
    if (settings::entropy_on &&
        settings::solver_type == SolverType::MONTE_CARLO)
      shannon_entropy();

    // Collect results and statistics
    calculate_generation_keff();
    calculate_average_keff();

    // Write generation output
    if (mpi::master && settings::verbosity >= 7) {
      print_generation();
    }
  }
}

void sample_source_particle(Particle& p, int64_t index_source)
{
  // Sample a particle from the source bank
  if (settings::run_mode == RunMode::EIGENVALUE) {
    p.from_source(&simulation::source_bank[index_source - 1]);
  } else if (settings::run_mode == RunMode::FIXED_SOURCE) {
    // initialize random number seed
    int64_t id = compute_transport_seed(compute_particle_id(index_source));
    uint64_t seed = init_seed(id, STREAM_SOURCE);
    // sample from external source distribution or custom library then set
    auto site = sample_external_source(&seed);
    p.from_source(&site);
  }
}

void initialize_particle_track(
  Particle& p, int64_t index_source, bool is_secondary)
{
  // Note: index_source is 1-based (first particle = 1), but current_work() is
  // stored as 0-based for direct use as an array index into
  // progeny_per_particle, source_bank, ifp banks, etc.
  if (!is_secondary) {
    sample_source_particle(p, index_source);
  }

  p.current_work() = index_source - 1;

  // set identifier for particle
  p.id() = compute_particle_id(index_source);

  // set progeny count to zero
  p.n_progeny() = 0;

  // Reset particle event counter
  p.n_event() = 0;

  // Initialize track counter (1 for this primary/secondary track)
  p.n_tracks() = 1;

  // Reset split counter
  p.n_split() = 0;

  // Reset weight window ratio
  p.ww_factor() = 0.0;

  // set particle history start weight
  p.wgt_born() = p.wgt();

  // Reset pulse_height_storage
  std::fill(p.pht_storage().begin(), p.pht_storage().end(), 0);

  // set random number seed
  int64_t particle_seed = compute_transport_seed(p.id());
  init_particle_seeds(particle_seed, p.seeds());

  // set particle trace
  p.trace() = false;
  if (simulation::current_batch == settings::trace_batch &&
      simulation::current_gen == settings::trace_gen &&
      p.id() == settings::trace_particle)
    p.trace() = true;

  // Set particle track.
  p.write_track() = check_track_criteria(p);

  // Set the particle's initial weight window value.
  if (!is_secondary) {
    p.wgt_ww_born() = -1.0;
    apply_weight_windows(p);
  }

  // Display message if high verbosity or trace is on
  if (settings::verbosity >= 9 || p.trace()) {
    write_message("Simulating Particle {}", p.id());
  }

  // Add particle's starting weight to count for normalizing tallies later
  if (!is_secondary) {
#pragma omp atomic
    simulation::total_weight += p.wgt();
  }

  // Force calculation of cross-sections by setting last energy to zero
  if (settings::run_CE) {
    p.invalidate_neutron_xs();
  }

  // Prepare to write out particle track.
  if (p.write_track())
    add_particle_track(p);
}

int overall_generation()
{
  using namespace simulation;
  return settings::gen_per_batch * (current_batch - 1) + current_gen;
}

int64_t compute_particle_id(int64_t index_source)
{
  if (settings::use_shared_secondary_bank) {
    return simulation::work_index[mpi::rank] + index_source +
           simulation::simulation_tracks_completed;
  } else {
    return simulation::work_index[mpi::rank] + index_source;
  }
}

int64_t compute_transport_seed(int64_t particle_id)
{
  if (settings::use_shared_secondary_bank) {
    return particle_id;
  } else {
    return (simulation::total_gen + overall_generation() - 1) *
             settings::n_particles +
           particle_id;
  }
}

void calculate_work(int64_t n_particles)
{
  // Determine minimum amount of particles to simulate on each processor
  int64_t min_work = n_particles / mpi::n_procs;

  // Determine number of processors that have one extra particle
  int64_t remainder = n_particles % mpi::n_procs;

  int64_t i_bank = 0;
  simulation::work_index.resize(mpi::n_procs + 1);
  simulation::work_index[0] = 0;
  for (int i = 0; i < mpi::n_procs; ++i) {
    // Number of particles for rank i
    int64_t work_i = i < remainder ? min_work + 1 : min_work;

    // Set number of particles
    if (mpi::rank == i)
      simulation::work_per_rank = work_i;

    // Set index into source bank for rank i
    i_bank += work_i;
    simulation::work_index[i + 1] = i_bank;
  }
}

void initialize_data()
{
  // Determine minimum/maximum energy for incident neutron/photon data
  data::energy_max = {INFTY, INFTY, INFTY, INFTY};
  data::energy_min = {0.0, 0.0, 0.0, 0.0};

  for (const auto& nuc : data::nuclides) {
    if (nuc->grid_.size() >= 1) {
      int neutron = ParticleType::neutron().transport_index();
      data::energy_min[neutron] =
        std::max(data::energy_min[neutron], nuc->grid_[0].energy.front());
      data::energy_max[neutron] =
        std::min(data::energy_max[neutron], nuc->grid_[0].energy.back());
    }
  }

  if (settings::photon_transport) {
    for (const auto& elem : data::elements) {
      if (elem->energy_.size() >= 1) {
        int photon = ParticleType::photon().transport_index();
        int n = elem->energy_.size();
        data::energy_min[photon] =
          std::max(data::energy_min[photon], std::exp(elem->energy_(1)));
        data::energy_max[photon] =
          std::min(data::energy_max[photon], std::exp(elem->energy_(n - 1)));
      }
    }

    if (settings::electron_treatment == ElectronTreatment::TTB) {
      // Determine if minimum/maximum energy for bremsstrahlung is greater/less
      // than the current minimum/maximum
      if (data::ttb_e_grid.size() >= 1) {
        int photon = ParticleType::photon().transport_index();
        int electron = ParticleType::electron().transport_index();
        int positron = ParticleType::positron().transport_index();
        int n_e = data::ttb_e_grid.size();

        const std::vector<int> charged = {electron, positron};
        for (auto t : charged) {
          data::energy_min[t] = std::exp(data::ttb_e_grid(1));
          data::energy_max[t] = std::exp(data::ttb_e_grid(n_e - 1));
        }

        data::energy_min[photon] =
          std::max(data::energy_min[photon], data::energy_min[electron]);

        data::energy_max[photon] =
          std::min(data::energy_max[photon], data::energy_max[electron]);
      }
    }
  }

  // Show which nuclide results in lowest energy for neutron transport
  for (const auto& nuc : data::nuclides) {
    // If a nuclide is present in a material that's not used in the model, its
    // grid has not been allocated
    if (nuc->grid_.size() > 0) {
      double max_E = nuc->grid_[0].energy.back();
      int neutron = ParticleType::neutron().transport_index();
      if (max_E == data::energy_max[neutron]) {
        write_message(7, "Maximum neutron transport energy: {} eV for {}",
          data::energy_max[neutron], nuc->name_);
        if (mpi::master && data::energy_max[neutron] < 20.0e6) {
          warning("Maximum neutron energy is below 20 MeV. This may bias "
                  "the results.");
        }
        break;
      }
    }
  }

  // Set up logarithmic grid for nuclides
  for (auto& nuc : data::nuclides) {
    nuc->init_grid();
  }
  int neutron = ParticleType::neutron().transport_index();
  simulation::log_spacing =
    std::log(data::energy_max[neutron] / data::energy_min[neutron]) /
    settings::n_log_bins;
}

#ifdef OPENMC_MPI
void broadcast_results()
{
  // Broadcast tally results so that each process has access to results
  for (auto& t : model::tallies) {
    auto& results = t->results_;
    mpi::broadcast(results.data(), results.size(), 0, mpi::intracomm);
  }

  // Also broadcast global tally results
  auto& gt = simulation::global_tallies;
  mpi::broadcast(gt.data(), gt.size(), 0, mpi::intracomm);

  // These guys are needed so that non-master processes can calculate the
  // combined estimate of k-effective
  double temp[] {
    simulation::k_col_abs, simulation::k_col_tra, simulation::k_abs_tra};
  mpi::broadcast(temp, 3, 0, mpi::intracomm);
  simulation::k_col_abs = temp[0];
  simulation::k_col_tra = temp[1];
  simulation::k_abs_tra = temp[2];
}

#endif

void free_memory_simulation()
{
  simulation::k_generation.clear();
  simulation::entropy.clear();
}

void transport_history_based_single_particle(Particle& p)
{
  while (p.alive()) {
    p.event_calculate_xs();
    TransportEvent event = TransportEvent::NONE;
    if (p.alive()) {
      event = p.event_advance();
    }
    if (p.alive()) {
      switch (event) {
      case TransportEvent::COLLISION:
        p.event_collide();
        break;
      case TransportEvent::SURFACE_CROSSING:
        p.event_cross_surface();
        break;
      case TransportEvent::NONE:
        break;
      }
    }
    p.event_check_limit_and_revive();
  }
  p.event_death();
}

void transport_history_based()
{
#pragma omp parallel
  {
    Particle p;
#pragma omp for schedule(runtime)
    for (int64_t i_work = 1; i_work <= simulation::work_per_rank; ++i_work) {
      initialize_particle_track(p, i_work, false);
      transport_history_based_single_particle(p);
    }
  }
}

// The shared secondary bank transport algorithm works in two phases. In the
// first phase, all primary particles are sampled then transported, and their
// secondary particles are deposited into a shared secondary bank. The second
// phase occurs in a loop, where all secondary tracks in the shared secondary
// bank are transported. Any secondary particles generated during this phase are
// deposited back into the shared secondary bank. The shared secondary bank is
// sorted for consistent ordering and load balanced across MPI ranks. This loop
// continues until there are no more secondary tracks left to transport.
void transport_history_based_shared_secondary()
{
  // Clear shared secondary banks from any prior use
  simulation::shared_secondary_bank_read.clear();
  simulation::shared_secondary_bank_write.clear();

  if (mpi::master) {
    write_message(fmt::format(" Primary source          particles: {}",
                    settings::n_particles),
      6);
  }

  simulation::progeny_per_particle.resize(simulation::work_per_rank);
  std::fill(simulation::progeny_per_particle.begin(),
    simulation::progeny_per_particle.end(), 0);

  vector<vector<SourceSite>> thread_banks(num_threads());

  // Phase 1: Transport primary particles and deposit first generation of
  // secondaries in the shared secondary bank
#pragma omp parallel
  {
    auto& thread_bank = thread_banks[thread_num()];
    Particle p;

#pragma omp for schedule(runtime)
    for (int64_t i = 1; i <= simulation::work_per_rank; i++) {
      initialize_particle_track(p, i, false);
      transport_history_based_single_particle(p);
      for (auto& site : p.local_secondary_bank()) {
        thread_bank.push_back(site);
      }
      p.local_secondary_bank().clear();
    }
  }
  collect_sorted_history_secondary_banks(thread_banks);
  thread_banks.clear();

  simulation::simulation_tracks_completed += settings::n_particles;

  // Phase 2: Now that the secondary bank has been populated, enter loop over
  // all secondary generations
  int n_generation_depth = 1;
  int64_t alive_secondary = 1;
  while (alive_secondary) {

    // Synchronize the shared secondary bank amongst all MPI ranks, such
    // that each MPI rank has an approximately equal number of secondary
    // tracks. Also reports the total number of secondaries alive across
    // all MPI ranks.
    alive_secondary = synchronize_global_secondary_bank(
      simulation::shared_secondary_bank_write);

    // Recalculate work for each MPI rank based on number of alive secondary
    // tracks
    calculate_work(alive_secondary);

    // Display the number of secondary tracks in this generation. This
    // is useful for user monitoring so as to see if the secondary population is
    // exploding and to determine how many generations of secondaries are being
    // transported.
    if (mpi::master) {
      write_message(fmt::format(" Secondary generation {:<2}    tracks: {}",
                      n_generation_depth, alive_secondary),
        6);
    }

    simulation::shared_secondary_bank_read =
      std::move(simulation::shared_secondary_bank_write);
    simulation::shared_secondary_bank_write = SharedArray<SourceSite>();
    simulation::progeny_per_particle.resize(
      simulation::shared_secondary_bank_read.size());
    std::fill(simulation::progeny_per_particle.begin(),
      simulation::progeny_per_particle.end(), 0);
    thread_banks.resize(num_threads());

    // Transport all secondary tracks from the shared secondary bank
#pragma omp parallel
    {
      auto& thread_bank = thread_banks[thread_num()];
      Particle p;

#pragma omp for schedule(runtime)
      for (int64_t i = 1; i <= simulation::shared_secondary_bank_read.size();
           i++) {
        initialize_particle_track(p, i, true);
        SourceSite& site = simulation::shared_secondary_bank_read[i - 1];
        p.event_revive_from_secondary(site);
        transport_history_based_single_particle(p);
        for (auto& secondary_site : p.local_secondary_bank()) {
          thread_bank.push_back(secondary_site);
        }
        p.local_secondary_bank().clear();
      }
    } // End of transport loop over tracks in shared secondary bank
    simulation::shared_secondary_bank_write =
      std::move(simulation::shared_secondary_bank_read);
    simulation::shared_secondary_bank_read = SharedArray<SourceSite>();
    collect_sorted_history_secondary_banks(thread_banks);
    thread_banks.clear();
    n_generation_depth++;
    simulation::simulation_tracks_completed += alive_secondary;
  } // End of loop over secondary generations

  // Reset work so that fission bank etc works correctly
  calculate_work(settings::n_particles);
}

void transport_event_based()
{
  int64_t remaining_work = simulation::work_per_rank;
  int64_t source_offset = 0;

  // To cap the total amount of memory used to store particle object data, the
  // number of particles in flight at any point in time can bet set. In the case
  // that the maximum in flight particle count is lower than the total number
  // of particles that need to be run this iteration, the event-based transport
  // loop is executed multiple times until all particles have been completed.
  while (remaining_work > 0) {
    // Figure out # of particles to run for this subiteration
    int64_t n_particles =
      std::min(remaining_work, settings::max_particles_in_flight);

    // Initialize all particle histories for this subiteration
    process_init_events(n_particles, source_offset);
    process_transport_events();
    process_death_events(n_particles);

    // Adjust remaining work and source offset variables
    remaining_work -= n_particles;
    source_offset += n_particles;
  }
}

void transport_event_based_shared_secondary()
{
  // Clear shared secondary banks from any prior use
  simulation::shared_secondary_bank_read.clear();
  simulation::shared_secondary_bank_write.clear();

  if (mpi::master) {
    write_message(fmt::format(" Primary source          particles: {}",
                    settings::n_particles),
      6);
  }

  simulation::progeny_per_particle.resize(simulation::work_per_rank);
  std::fill(simulation::progeny_per_particle.begin(),
    simulation::progeny_per_particle.end(), 0);

  // Phase 1: Transport primary particles using event-based processing and
  // deposit first generation of secondaries in the shared secondary bank
  int64_t remaining_work = simulation::work_per_rank;
  int64_t source_offset = 0;

  while (remaining_work > 0) {
    int64_t n_particles =
      std::min(remaining_work, settings::max_particles_in_flight);

    process_init_events(n_particles, source_offset);
    process_transport_events();
    process_death_events(n_particles);

    collect_event_secondary_banks(n_particles);

    remaining_work -= n_particles;
    source_offset += n_particles;
  }

  simulation::simulation_tracks_completed += settings::n_particles;

  // Phase 2: Now that the secondary bank has been populated, enter loop over
  // all secondary generations
  int n_generation_depth = 1;
  int64_t alive_secondary = 1;
  while (alive_secondary) {

    // Sort the shared secondary bank by parent ID then progeny ID to
    // ensure reproducibility.
    sort_bank(simulation::shared_secondary_bank_write, false);

    // Synchronize the shared secondary bank amongst all MPI ranks, such
    // that each MPI rank has an approximately equal number of secondary
    // tracks.
    alive_secondary = synchronize_global_secondary_bank(
      simulation::shared_secondary_bank_write);

    // Recalculate work for each MPI rank based on number of alive secondary
    // tracks
    calculate_work(alive_secondary);

    if (mpi::master) {
      write_message(fmt::format(" Secondary generation {:<2}    tracks: {}",
                      n_generation_depth, alive_secondary),
        6);
    }

    simulation::shared_secondary_bank_read =
      std::move(simulation::shared_secondary_bank_write);
    simulation::shared_secondary_bank_write = SharedArray<SourceSite>();
    simulation::progeny_per_particle.resize(
      simulation::shared_secondary_bank_read.size());
    std::fill(simulation::progeny_per_particle.begin(),
      simulation::progeny_per_particle.end(), 0);

    // Ensure particle buffer is large enough for this secondary generation
    int64_t sec_buffer_length = std::min(
      static_cast<int64_t>(simulation::shared_secondary_bank_read.size()),
      settings::max_particles_in_flight);
    if (sec_buffer_length >
        static_cast<int64_t>(simulation::particles.size())) {
      init_event_queues(sec_buffer_length);
    }

    // Transport secondary tracks using event-based processing
    int64_t sec_remaining = simulation::shared_secondary_bank_read.size();
    int64_t sec_offset = 0;

    while (sec_remaining > 0) {
      int64_t n_particles =
        std::min(sec_remaining, settings::max_particles_in_flight);

      process_init_secondary_events(
        n_particles, sec_offset, simulation::shared_secondary_bank_read);
      process_transport_events();
      process_death_events(n_particles);

      collect_event_secondary_banks(n_particles);

      sec_remaining -= n_particles;
      sec_offset += n_particles;
    } // End of subiteration loop over secondary tracks
    n_generation_depth++;
    simulation::simulation_tracks_completed += alive_secondary;
  } // End of loop over secondary generations

  // Reset work so that fission bank etc works correctly
  calculate_work(settings::n_particles);
}

extern "C" int openmc_get_current_batch()
{
  return simulation::current_batch;
}

} // namespace openmc
