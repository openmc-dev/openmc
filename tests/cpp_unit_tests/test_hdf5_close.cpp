#include "openmc/hdf5_interface.h"

#include <string>

int main(int argc, char* argv[])
{
  if (argc != 3)
    return 2;
  const std::string mode = argv[1];
  const std::string filename = argv[2];

  // Semi-close mode rejects closing a file while a dataset is still open.
  hid_t fapl = H5Pcreate(H5P_FILE_ACCESS);
  if (H5Pset_fclose_degree(fapl, H5F_CLOSE_SEMI) < 0)
    return 2;
  hid_t file = H5Fcreate(filename.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, fapl);
  H5Pclose(fapl);
  if (file < 0)
    return 2;
  openmc::write_dataset(file, "value", 42);
  hid_t dataset = openmc::open_dataset(file, "value");

  if (mode == "file")
    openmc::file_close(file);
  openmc::close_dataset(dataset);
  if (mode == "dataset")
    openmc::close_dataset(dataset); // Closing a stale handle must fail.
  openmc::file_close(file);

  if (mode != "roundtrip")
    return 0;

  file = openmc::file_open(filename, 'r');
  int value = 0;
  openmc::read_dataset(file, "value", value);
  openmc::file_close(file);
  return value == 42 ? 0 : 1;
}
