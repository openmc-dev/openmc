#ifndef OPENMC_CAPI_H
#define OPENMC_CAPI_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

//! Run a stochastic volume calculation
//
//! \return Status (negative if an error occurred)
int openmc_calculate_volumes();

int openmc_cell_filter_get_bins(
  int32_t index, const int32_t** cells, int32_t* n);

//! Get the fill for a cell
//
//! \param index Index in the cells array
//! \param type Type of the fill
//! \param indices Array of material indices for cell
//! \param n Length of indices array
//! \return Status (negative if an error occurred)
int openmc_cell_get_fill(
  int32_t index, int* type, int32_t** indices, int32_t* n);

//! Get the ID of a cell
//
//! \param index Index in the cells array
//! \param id ID of the cell
//! \return Status (negative if an error occurred)
int openmc_cell_get_id(int32_t index, int32_t* id);

//! Get the temperature of a cell
//
//! \param index Index in the cells array
//! \param instance Which instance of the cell. If a null pointer is
//!                 passed, the temperature of the first instance is returned.
//! \param T temperature of the cell
//!\return Status (negative if an error occurred)
int openmc_cell_get_temperature(
  int32_t index, const int32_t* instance, double* T);

int openmc_cell_get_density(
  int32_t index, const int32_t* instance, double* rho);
int openmc_cell_get_translation(int32_t index, double xyz[]);
int openmc_cell_get_rotation(int32_t index, double rot[], size_t* n);
int openmc_cell_get_name(int32_t index, const char** name);
int openmc_cell_get_num_instances(int32_t index, int32_t* num_instances);
int openmc_cell_set_name(int32_t index, const char* name);
int openmc_cell_set_fill(
  int32_t index, int type, int32_t n, const int32_t* indices);
int openmc_cell_set_id(int32_t index, int32_t id);
int openmc_cell_set_temperature(
  int32_t index, double T, const int32_t* instance, bool set_contained = false);
int openmc_cell_set_density(int32_t index, double rho, const int32_t* instance,
  bool set_contained = false);
int openmc_cell_set_translation(int32_t index, const double xyz[]);
int openmc_cell_set_rotation(int32_t index, const double rot[], size_t rot_len);
int openmc_dagmc_universe_get_cell_ids(
  int32_t univ_id, int32_t* ids, size_t* n);
int openmc_dagmc_universe_get_num_cells(int32_t univ_id, size_t* n);
int openmc_energy_filter_get_bins(
  int32_t index, const double** energies, size_t* n);
int openmc_energy_filter_set_bins(
  int32_t index, size_t n, const double* energies);
int openmc_energyfunc_filter_get_energy(
  int32_t index, size_t* n, const double** energy);
int openmc_energyfunc_filter_get_y(int32_t index, size_t* n, const double** y);
int openmc_energyfunc_filter_set_data(
  int32_t index, size_t n, const double* energies, const double* y);
int openmc_energyfunc_filter_set_interpolation(
  int32_t index, const char* interp);
int openmc_energyfunc_filter_get_interpolation(int32_t index, int* interp);
int openmc_extend_cells(int32_t n, int32_t* index_start, int32_t* index_end);
int openmc_extend_filters(int32_t n, int32_t* index_start, int32_t* index_end);
int openmc_extend_materials(
  int32_t n, int32_t* index_start, int32_t* index_end);
int openmc_extend_meshes(
  int32_t n, const char* type, int32_t* index_start, int32_t* index_end);
int openmc_extend_tallies(int32_t n, int32_t* index_start, int32_t* index_end);
int openmc_filter_get_id(int32_t index, int32_t* id);
int openmc_filter_get_type(int32_t index, char* type);
int openmc_filter_get_num_bins(int32_t index, int* n_bins);
int openmc_filter_set_id(int32_t index, int32_t id);
int openmc_finalize();
int openmc_find_cell(const double* xyz, int32_t* index, int32_t* instance);
int openmc_cell_bounding_box(const int32_t index, double* llc, double* urc);
int openmc_global_bounding_box(double* llc, double* urc);
int openmc_fission_bank(void** ptr, int64_t* n);
int openmc_get_cell_index(int32_t id, int32_t* index);
int openmc_get_filter_index(int32_t id, int32_t* index);
void openmc_get_filter_next_id(int32_t* id);
int openmc_get_keff(double k_combined[]);
int openmc_get_material_index(int32_t id, int32_t* index);
int openmc_get_mesh_index(int32_t id, int32_t* index);
int openmc_get_n_batches(int* n_batches, bool get_max_batches);
int openmc_get_nuclide_index(const char name[], int* index);

//! Add an unstructured mesh from a file.
//!
//! \param[in] filename Path to the mesh file
//! \param[in] library Mesh library: "moab" or "libmesh"
//! \param[in] interface Mesh interface: "native" or "xdg"
//! \param[in] length_multiplier Coordinate scaling factor; 1.0 leaves unchanged
//! \param[in] options Native spatial search options; null means none.
//! Ignored by XDG.
//! \param[in] id Unique mesh ID, or -1 for automatic assignment
//! \param[out] index Zero-based index of the new mesh
//! \return 0 on success; OPENMC_E_INVALID_ARGUMENT for an unsupported
//! interface, library, or XDG backend
int openmc_add_unstructured_mesh(const char filename[], const char library[],
  const char interface[], double length_multiplier, const char options[],
  int32_t id, int32_t* index);

int64_t openmc_get_seed();
uint64_t openmc_get_stride();
int openmc_get_tally_index(int32_t id, int32_t* index);
void openmc_get_tally_next_id(int32_t* id);
int openmc_global_tallies(double** ptr);
int openmc_hard_reset();
int openmc_init(int argc, char* argv[], const void* intracomm);

//! Run OpenMC as a command-line application.
//!
//! This function initializes OpenMC, executes the requested run mode, and
//! finalizes the library.
//! \param argc Number of command-line arguments (including command)
//! \param argv Command-line arguments
//! \return Exit status
int openmc_main(int argc, char* argv[]);

bool openmc_is_statepoint_batch();
int openmc_legendre_filter_get_order(int32_t index, int* order);
int openmc_legendre_filter_set_order(int32_t index, int order);
int openmc_load_nuclide(const char* name, const double* temps, int n);
int openmc_material_add_nuclide(
  int32_t index, const char name[], double density);
int openmc_material_get_densities(
  int32_t index, const int** nuclides, const double** densities, int* n);
int openmc_material_get_id(int32_t index, int32_t* id);
int openmc_material_get_fissionable(int32_t index, bool* fissionable);
int openmc_material_get_density(int32_t index, double* density);
int openmc_material_get_volume(int32_t index, double* volume);
int openmc_material_set_density(
  int32_t index, double density, const char* units);
int openmc_material_set_densities(
  int32_t index, int n, const char** name, const double* density);
int openmc_material_set_id(int32_t index, int32_t id);
int openmc_material_get_name(int32_t index, const char** name);
int openmc_material_set_name(int32_t index, const char* name);
int openmc_material_set_volume(int32_t index, double volume);
int openmc_material_get_depletable(int32_t index, bool* depletable);
int openmc_material_set_depletable(int32_t index, bool depletable);
int openmc_material_filter_get_bins(
  int32_t index, const int32_t** bins, size_t* n);
int openmc_material_filter_set_bins(
  int32_t index, size_t n, const int32_t* bins);
int openmc_mesh_filter_get_mesh(int32_t index, int32_t* index_mesh);
int openmc_mesh_filter_set_mesh(int32_t index, int32_t index_mesh);
int openmc_mesh_filter_get_translation(int32_t index, double translation[3]);
int openmc_mesh_filter_set_translation(int32_t index, double translation[3]);
int openmc_mesh_get_id(int32_t index, int32_t* id);
int openmc_mesh_set_id(int32_t index, int32_t id);
int openmc_mesh_get_name(int32_t index, const char** name);
int openmc_mesh_set_name(int32_t index, const char* name);
int openmc_mesh_get_n_elements(int32_t index, size_t* n);
int openmc_mesh_get_volumes(int32_t index, double* volumes);
int openmc_mesh_material_volumes(int32_t index, int nx, int ny, int nz,
  int max_mats, int32_t* materials, double* volumes, double* bboxes);
int openmc_meshsurface_filter_get_mesh(int32_t index, int32_t* index_mesh);
int openmc_meshsurface_filter_set_mesh(int32_t index, int32_t index_mesh);
int openmc_cylindrical_mesh_get_origin(int32_t index, double origin[3]);
int openmc_cylindrical_mesh_set_origin(int32_t index, const double origin[3]);
int openmc_spherical_mesh_get_origin(int32_t index, double origin[3]);
int openmc_spherical_mesh_set_origin(int32_t index, const double origin[3]);
int openmc_new_filter(const char* type, int32_t* index);
int openmc_next_batch(int* status);
int openmc_nuclide_name(int index, const char** name);
int openmc_plot_geometry();
// Deprecated; use openmc_slice_data.
int openmc_id_map(const void* slice, int32_t* data_out);
// Deprecated; use openmc_slice_data.
int openmc_property_map(const void* slice, double* data_out);
int openmc_slice_data(const double origin[3], const double u_span[3],
  const double v_span[3], const size_t pixels[2], bool show_overlaps, int level,
  int32_t filter_index, int32_t* geom_data, double* property_data);
int openmc_get_plot_index(int32_t id, int32_t* index);
int openmc_plot_get_id(int32_t index, int32_t* id);
int openmc_plot_set_id(int32_t index, int32_t id);
int openmc_solidraytrace_plot_create(int32_t* index);
int openmc_solidraytrace_plot_get_pixels(
  int32_t index, int32_t* width, int32_t* height);
int openmc_solidraytrace_plot_set_pixels(
  int32_t index, int32_t width, int32_t height);
int openmc_solidraytrace_plot_get_color_by(int32_t index, int32_t* color_by);
int openmc_solidraytrace_plot_set_color_by(int32_t index, int32_t color_by);
int openmc_solidraytrace_plot_set_default_colors(int32_t index);
int openmc_solidraytrace_plot_set_all_opaque(int32_t index);
int openmc_solidraytrace_plot_set_opaque(
  int32_t index, int32_t id, bool visible);
int openmc_solidraytrace_plot_set_color(
  int32_t index, int32_t id, uint8_t r, uint8_t g, uint8_t b);
int openmc_solidraytrace_plot_get_camera_position(
  int32_t index, double* x, double* y, double* z);
int openmc_solidraytrace_plot_set_camera_position(
  int32_t index, double x, double y, double z);
int openmc_solidraytrace_plot_get_look_at(
  int32_t index, double* x, double* y, double* z);
int openmc_solidraytrace_plot_set_look_at(
  int32_t index, double x, double y, double z);
int openmc_solidraytrace_plot_get_up(
  int32_t index, double* x, double* y, double* z);
int openmc_solidraytrace_plot_set_up(
  int32_t index, double x, double y, double z);
int openmc_solidraytrace_plot_get_light_position(
  int32_t index, double* x, double* y, double* z);
int openmc_solidraytrace_plot_set_light_position(
  int32_t index, double x, double y, double z);
int openmc_solidraytrace_plot_get_fov(int32_t index, double* fov);
int openmc_solidraytrace_plot_set_fov(int32_t index, double fov);
int openmc_solidraytrace_plot_update_view(int32_t index);
int openmc_solidraytrace_plot_create_image(
  int32_t index, uint8_t* data_out, int32_t width, int32_t height);
int openmc_solidraytrace_plot_get_color(
  int32_t index, int32_t id, uint8_t* r, uint8_t* g, uint8_t* b);
int openmc_solidraytrace_plot_get_diffuse_fraction(
  int32_t index, double* diffuse_fraction);
int openmc_solidraytrace_plot_set_diffuse_fraction(
  int32_t index, double diffuse_fraction);
int openmc_rectilinear_mesh_get_grid(int32_t index, double** grid_x, int* nx,
  double** grid_y, int* ny, double** grid_z, int* nz);
int openmc_rectilinear_mesh_set_grid(int32_t index, const double* grid_x,
  const int nx, const double* grid_y, const int ny, const double* grid_z,
  const int nz);
int openmc_regular_mesh_get_dimension(int32_t index, int** id, int* n);
int openmc_regular_mesh_get_params(
  int32_t index, double** ll, double** ur, double** width, int* n);
int openmc_regular_mesh_set_dimension(int32_t index, int n, const int* dims);
int openmc_regular_mesh_set_params(int32_t index, int n, const double* ll,
  const double* ur, const double* width);
int openmc_remove_tally(int32_t index);
int openmc_reset();
int openmc_reset_timers();
int openmc_run();
void openmc_run_random_ray();
int openmc_sample_external_source(size_t n, uint64_t* seed, void* sites);
void openmc_set_seed(int64_t new_seed);
void openmc_set_stride(uint64_t new_stride);
int openmc_set_n_batches(
  int32_t n_batches, bool set_max_batches, bool add_statepoint_batch);
int openmc_simulation_finalize();
int openmc_simulation_init();
int openmc_source_bank(void** ptr, int64_t* n);
int openmc_spatial_legendre_filter_get_order(int32_t index, int* order);
int openmc_spatial_legendre_filter_get_params(
  int32_t index, int* axis, double* min, double* max);
int openmc_spatial_legendre_filter_set_order(int32_t index, int order);
int openmc_spatial_legendre_filter_set_params(
  int32_t index, const int* axis, const double* min, const double* max);
int openmc_sphharm_filter_get_order(int32_t index, int* order);
int openmc_sphharm_filter_get_cosine(int32_t index, char cosine[]);
int openmc_sphharm_filter_set_order(int32_t index, int order);
int openmc_sphharm_filter_set_cosine(int32_t index, const char cosine[]);
int openmc_statepoint_write(const char* filename, bool* write_source);
int openmc_statepoint_load(const char* filename);
int openmc_tally_allocate(int32_t index, const char* type);
int openmc_tally_get_active(int32_t index, bool* active);
int openmc_tally_get_estimator(int32_t index, int* estimator);
int openmc_tally_get_id(int32_t index, int32_t* id);
int openmc_tally_get_filters(int32_t index, const int32_t** indices, size_t* n);
int openmc_tally_get_n_realizations(int32_t index, int32_t* n);
int openmc_tally_get_nuclides(int32_t index, int** nuclides, int* n);
int openmc_tally_get_scores(int32_t index, int** scores, int* n);
int openmc_tally_get_type(int32_t index, int32_t* type);
int openmc_tally_get_writable(int32_t index, bool* writable);
int openmc_tally_reset(int32_t index);
int openmc_tally_results(int32_t index, double** ptr, size_t shape_[3]);
int openmc_tally_set_active(int32_t index, bool active);
int openmc_tally_set_estimator(int32_t index, const char* estimator);
int openmc_tally_set_filters(int32_t index, size_t n, const int32_t* indices);
int openmc_tally_set_id(int32_t index, int32_t id);
int openmc_tally_set_nuclides(int32_t index, int n, const char** nuclides);
int openmc_tally_set_scores(int32_t index, int n, const char** scores);
int openmc_tally_set_type(int32_t index, const char* type);
int openmc_tally_set_writable(int32_t index, bool writable);

//! Set the temperature at a given index in the temperature field
//
//! \param[in] index Index in the field
//! \param[in] temperature Temperature value to apply
//! \return Status (negative if an error occurred)
int openmc_temperature_field_set_temperature(int32_t index, double temperature);

//! Get the mesh associated with the temperature field
//
//! \param[out] index Index in the meshes array, or C_NONE if no temperature
//!   field is configured
//! \return Status (negative if an error occurred)
int openmc_temperature_field_get_mesh(int32_t* index);

//! Get the temperature at a given index in the temperature field
//
//! \param[in] index Index in the field
//! \param[out] temperature Temperature value at the given index
//! \return Status (negative if an error occurred)
int openmc_temperature_field_get_temperature(
  int32_t index, double* temperature);

int openmc_get_weight_windows_index(int32_t id, int32_t* idx);
int openmc_weight_windows_get_id(int32_t index, int32_t* id);
int openmc_weight_windows_set_id(int32_t index, int32_t id);

//! Return the temperature field size (number of values)
//
//! \return Number of values in the temperature field
size_t openmc_temperature_field_size();

//! Updates weight window values using the specified tally
//! \param[in] ww_idx Index of the weight window object
//! \param[in] tally_idx Index of the tally to use for the update
//! \param[in] value Tally value to use for the update (one of 'mean',
//! 'rel_err') \param[in] threshold Relative error threshold for applied results
//! \param[in] ratio Upper to lower weight window bound ratio
int openmc_weight_windows_update_magic(int32_t ww_idx, int32_t tally_idx,
  const char* value, double threshold, double ratio);

int openmc_extend_weight_windows(
  int32_t n, int32_t* index_start, int32_t* index_end);
int openmc_weight_windows_get_mesh(int32_t index, int32_t* mesh_idx);
int openmc_weight_windows_set_mesh(int32_t index, int32_t mesh_idx);
int openmc_weight_windows_set_energy_bounds(
  int32_t index, double* e_bounds, size_t e_bounds_size);
int openmc_weight_windows_get_energy_bounds(
  int32_t index, const double** e_bounds, size_t* e_bounds_size);
int openmc_weight_windows_set_particle(int32_t index, int32_t particle);
int openmc_weight_windows_get_particle(int32_t index, int32_t* particle);
int openmc_weight_windows_get_bounds(int32_t index, const double** lower_bounds,
  const double** upper_bounds, size_t* size);
int openmc_weight_windows_set_bounds(int32_t index, const double* lower_bounds,
  const double* upper_bounds, size_t size);
int openmc_weight_windows_get_survival_ratio(int32_t index, double* ratio);
int openmc_weight_windows_set_survival_ratio(int32_t index, double ratio);
int openmc_weight_windows_get_max_lower_bound_ratio(
  int32_t index, double* lb_ratio);
int openmc_weight_windows_set_max_lower_bound_ratio(
  int32_t index, double lb_ratio);
int openmc_weight_windows_get_weight_cutoff(int32_t index, double* cutoff);
int openmc_weight_windows_set_weight_cutoff(int32_t index, double cutoff);
int openmc_weight_windows_get_max_split(int32_t index, int* max_split);
int openmc_weight_windows_set_max_split(int32_t index, int max_split);
size_t openmc_weight_windows_size();
size_t openmc_plots_size();
int openmc_weight_windows_export(const char* filename = nullptr);
int openmc_weight_windows_import(const char* filename = nullptr);
int openmc_zernike_filter_get_order(int32_t index, int* order);
int openmc_zernike_filter_get_params(
  int32_t index, double* x, double* y, double* r);
int openmc_zernike_filter_set_order(int32_t index, int order);
int openmc_zernike_filter_set_params(
  int32_t index, const double* x, const double* y, const double* r);

int openmc_particle_filter_get_bins(int32_t idx, int32_t bins[]);

//! Sets the mesh and energy grid for CMFD reweight
//! \param[in] meshtally_id id of CMFD Mesh Tally
//! \param[in] cmfd_indices indices storing spatial and energy dimensions of
//! CMFD problem \param[in] norm CMFD normalization factor
void openmc_initialize_mesh_egrid(
  const int meshtally_id, const int* cmfd_indices, const double norm);

//! Sets the mesh and energy grid for CMFD reweight
//! \param[in] feedback whether or not to run CMFD feedback
//! \param[in] cmfd_src computed CMFD source
void openmc_cmfd_reweight(const bool feedback, const double* cmfd_src);

//! Sets the fixed variables that are used for CMFD linear solver
//! \param[in] indptr CSR format index pointer array of loss matrix
//! \param[in] len_indptr length of indptr
//! \param[in] indices CSR format index array of loss matrix
//! \param[in] n_elements number of non-zero elements in CMFD loss matrix
//! \param[in] dim dimension n of nxn CMFD loss matrix
//! \param[in] spectral spectral radius of CMFD matrices and tolerances
//! \param[in] map coremap for problem, storing accelerated regions
//! \param[in] use_all_threads whether to use all threads when running CMFD
//! solver
void openmc_initialize_linsolver(const int* indptr, int len_indptr,
  const int* indices, int n_elements, int dim, double spectral, const int* map,
  bool use_all_threads);

//! Runs a Gauss Seidel linear solver to solve CMFD matrix equations
//! linear solver
//! \param[in] A_data CSR format data array of coefficient matrix
//! \param[in] b right hand side vector
//! \param[out] x unknown vector
//! \param[in] tol tolerance on final error
//! \return number of inner iterations required to reach convergence
int openmc_run_linsolver(
  const double* A_data, const double* b, double* x, double tol);

//! Export physical properties for model
//! \param[in] filename Filename to write to
//! \return Error code
int openmc_properties_export(const char* filename);

//! Import physical properties for model
//! \param[in] filename Filename to read from
// \return Error code
int openmc_properties_import(const char* filename);

//! Solve a Bateman system dN/dt = A*N over interval dt using CRAM.
//!
//! The transmutation matrix A is provided in CSC (Compressed Sparse Column)
//! format. The result is written to a caller-allocated output buffer.
//!
//! All pointer arguments must be non-null. Column pointers start at zero
//! and are nondecreasing, with indptr[n] equal to nnz. Zero-based row
//! indices must be strictly increasing within each column.
//!
//! \param[in] n         Matrix dimension (number of nuclides)
//! \param[in] indptr    CSC column pointers [n+1]
//! \param[in] indices   CSC row indices [nnz]
//! \param[in] data      CSC nonzero values [nnz]
//! \param[in] n0        Initial atom densities [n]
//! \param[in] dt        Time interval in seconds
//! \param[in] order     CRAM approximation order (16 or 48)
//! \param[in] substeps  Positive number of equal substeps within dt
//! \param[out] result   Final atom densities [n]
//! \return Error code
int openmc_cram_solve(int n, const int* indptr, const int* indices,
  const double* data, const double* n0, double dt, int order, int substeps,
  double* result);

//! Get whether an optional build feature is enabled.
//!
//! Supported feature names are ``dagmc``, ``xdg``, ``libmesh``, ``strict_fp``,
//! and ``uwuw``. To check for support of specific mesh libraries enabled for
//! XDG, use the feature name ``xdg-<library>``, where ``<library>`` is the name
//! of the specific mesh library.
//! \param feature Name of the feature to query
//! \param enabled Whether the feature is enabled
//! \return Error code
int openmc_get_feature_enabled(const char* feature, bool* enabled);

// Simulation state

//! Get the current batch number.
//!
//! \return Current batch number
int openmc_get_current_batch();

//! Get the number of coordinate levels in the geometry.
//!
//! \return Number of coordinate levels
int openmc_get_n_coord_levels();

//! Get the number of realizations in the global tally results.
//!
//! \return Number of realizations
int32_t openmc_get_n_realizations();

//! Determine whether the current process is the master process.
//!
//! \return True if the current process is the master process
bool openmc_master();

// Settings

//! Get a boolean setting.
//!
//! \param name Name of the setting
//! \param value Value of the setting
//! \return Status (negative if an error occurred)
int openmc_setting_get_bool(const char* name, bool* value);

//! Get a double-precision floating-point setting.
//!
//! \param name Name of the setting
//! \param value Value of the setting
//! \return Status (negative if an error occurred)
int openmc_setting_get_double(const char* name, double* value);

//! Get a 32-bit integer setting.
//!
//! \param name Name of the setting
//! \param value Value of the setting
//! \return Status (negative if an error occurred)
int openmc_setting_get_int32(const char* name, int32_t* value);

//! Get a 64-bit integer setting.
//!
//! \param name Name of the setting
//! \param value Value of the setting
//! \return Status (negative if an error occurred)
int openmc_setting_get_int64(const char* name, int64_t* value);

//! Get a string setting.
//!
//! \param name Name of the setting
//! \param value Value of the setting
//! \return Status (negative if an error occurred)
int openmc_setting_get_string(const char* name, const char** value);

//! Set a boolean setting.
//!
//! \param name Name of the setting
//! \param value Value of the setting
//! \return Status (negative if an error occurred)
int openmc_setting_set_bool(const char* name, bool value);

//! Set a double-precision floating-point setting.
//!
//! \param name Name of the setting
//! \param value Value of the setting
//! \return Status (negative if an error occurred)
int openmc_setting_set_double(const char* name, double value);

//! Set a 32-bit integer setting.
//!
//! \param name Name of the setting
//! \param value Value of the setting
//! \return Status (negative if an error occurred)
int openmc_setting_set_int32(const char* name, int32_t value);

//! Set a 64-bit integer setting.
//!
//! \param name Name of the setting
//! \param value Value of the setting
//! \return Status (negative if an error occurred)
int openmc_setting_set_int64(const char* name, int64_t value);

//! Return the message associated with the most recent C API error.
//!
//! The returned pointer is valid until the next error message is set.
const char* openmc_get_err_msg();

typedef enum OpenmcErrorCode {
  OPENMC_E_WARNING = 1,
  OPENMC_E_UNASSIGNED = -1,
  OPENMC_E_ALLOCATE = -2,
  OPENMC_E_OUT_OF_BOUNDS = -3,
  OPENMC_E_INVALID_SIZE = -4,
  OPENMC_E_INVALID_ARGUMENT = -5,
  OPENMC_E_INVALID_TYPE = -6,
  OPENMC_E_INVALID_ID = -7,
  OPENMC_E_GEOMETRY = -8,
  OPENMC_E_DATA = -9,
  OPENMC_E_PHYSICS = -10
} OpenmcErrorCode;

#ifdef __cplusplus
}
#endif

#endif // OPENMC_CAPI_H
