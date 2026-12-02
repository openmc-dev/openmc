#ifndef OPENMC_DECOMPOSITION_MAP_H
#define OPENMC_DECOMPOSITION_MAP_H

#include "openmc/random_ray/flat_source_domain.h"
#include "openmc/random_ray/source_region.h"
#include "openmc/vector.h"
#ifdef OPENMC_MPI
#include <mpi.h>
#endif

namespace openmc {

class DecompositionMap;

namespace mpi {
extern DecompositionMap decomp_map;
} // namespace mpi

// What DecompositionMap::process_sr_fields() does with each field of a source
// region: only count its bytes, copy it into a buffer, or copy it back out
enum class SRProcessMode { SIZE, PACK, UNPACK };

class DecompositionMap {
public:
  //----------------------------------------------------------------------------
  // Constructors
  DecompositionMap();

  //----------------------------------------------------------------------------
  // Methods

  // Methods to find rank centres that divide spatial domain up into equal
  // Voronoi volumes
  void initialize();
  void generate_rank_centers();
  void calculate_grid_points(int grid_points_total);
  void initialize_voronoi_centers();
  void calculate_voronoi(
    vector<Position>& position_sum_per_rank, vector<int>& num_points_per_rank);
  Position calculate_centroids(
    const Position position_sum, const int num_points, int rank);

  // Methods to create and update subdomain list and exchange source region data
  void exchange_sr_info(
    ParallelMap<SourceRegionKey, SourceRegion, SourceRegionKey::HashFunctor>&
      discovered_source_regions);
  bool any_discovered_source_regions(
    ParallelMap<SourceRegionKey, SourceRegion, SourceRegionKey::HashFunctor>&
      discovered_source_regions);
  // Transfer of source regions between ranks as fixed-size packed records.
  // process_sr_fields() lists the fields once and, depending on the mode,
  // packs them into buf, unpacks them from buf, or only measures the record;
  // it returns the record size in bytes.
  size_t process_sr_fields(
    SourceRegion& sr, char* buf, SRProcessMode mode) const;
  // Send / receive one source region (one blocking message)
  void send_sr_data(int receiver, SourceRegion& sr_send);
  void receive_sr_data(int sender, SourceRegion& sr_recv);

  // Methods for balancing the load between ranks
  void balance_load(FlatSourceDomain* domain);
  void update_load(FlatSourceDomain* domain, bool check_all_ranks,
    vector<double>& rank_load_combined, vector<double>& load_ratio);
  void redistribute_source_regions(FlatSourceDomain* domain);

  // Methods to find owner of source region
  int find_owner(SourceRegionKey sr_key, Position r,
    ParallelMap<SourceRegionKey, SourceRegion, SourceRegionKey::HashFunctor>&
      discovered_source_regions);
  int find_closest_rank(Position r, bool test_all_ranks);

  // Method to calculate the load per rank based on the total number of hits in
  // all source regions of a rank
  void calculate_rank_load(
    FlatSourceDomain* domain, double batch_transport_time);
  double calculate_load_ratio(int rank);

  //----------------------------------------------------------------------------
  // Public data members

  // Map that relates a SourceRegionKey to the index of the MPI rank that
  // contains that source region in its subdomain.
  std::unordered_map<SourceRegionKey, int, SourceRegionKey::HashFunctor>
    subdomain_map_;

  // Neighbors of each rank's Voronoi cell
  std::unordered_set<int> my_neighbors_;

  // Data to estimate rank loads
  vector<uint64_t>
    num_base_source_region_RT_;      // number of base source region ray trace
                                     // operations per base source region
  vector<uint64_t> num_mesh_bin_RT_; // number of mesh bin ray trace operations
                                     // per base source region
  vector<double> ray_tracing_cost_;
  vector<double> volume_base_sr_;
  vector<double> measured_rank_load_fractions_;

  // Load optimization
  vector<double> rank_weights_;
  double target_load_;

private:
  //----------------------------------------------------------------------------
  // Private methods

  // Helpers of process_sr_fields(): pack, unpack or only count the bytes of one
  // field of a source region record, or of one of its group-wise arrays
  void process_bytes(
    void* field, size_t n, char* buf, size_t& offset, SRProcessMode mode) const;
  template<typename T>
  void process_array(vector<T>& v, size_t n, char* buf, size_t& offset,
    SRProcessMode mode) const;

#ifdef OPENMC_MPI
  // Start receiving / sending a buffer as messages of at most
  // MAX_MPI_MESSAGE_BYTES
  void start_chunked_receive(
    char* buf, size_t bytes, int sender, vector<MPI_Request>& requests) const;
  void start_chunked_send(
    char* buf, size_t bytes, int receiver, vector<MPI_Request>& requests) const;
#endif

  // Bytes per transferred source region
  size_t sr_record_bytes(bool needs_angular_flux) const;

  //----------------------------------------------------------------------------
  // Private data members
  SpatialBox* spatial_box_ = nullptr;

  // Voronoi cell calculation
  vector<Position> grid_points_;
  int grid_points_per_rank_ {125}; // default 5x5x5 grid points per rank
  vector<Position> rank_centers_;  // centers of each rank's Voronoi cell

  // Load calculation
  vector<double> estimated_rank_load_fractions_;
  vector<double> estimated_rank_load_totals_;
  double estimated_load_sum_;

  // Coefficients for load calculation
  double C1_ = 1.0;
  double C2_ = 0.1;
  double C3_ = 0.1;

  // Load optimization
  double imbalance_tolerance_ = 0.01; // 1% imbalance tolerance
  double optimization_history_factor_ = 1.0;

  // Miscellaneous
  uint64_t n_base_sr_;
  int negroups_;
  int nangles_ {1};
  double max_domain_length_;
  bool is_linear_;
  bool is_adaptive_;
  size_t sr_record_bytes_ {0}; //!< Bytes per transferred source region

}; // class DecompositionMap

} // namespace openmc

#endif // OPENMC_DECOMPOSITION_MAP_H
