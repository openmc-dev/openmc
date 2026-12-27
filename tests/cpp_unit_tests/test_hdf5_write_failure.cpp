#include "openmc/hdf5_interface.h"

#include <string>

int main(int argc, char* argv[])
{
  if (argc != 2)
    return 2;
  const std::string mode = argv[1];
  if (mode != "attribute" && mode != "dataset" && mode != "empty_attribute")
    return 2;

  const std::string filename = "test_hdf5_write_failure_" + mode + ".h5";
  const hid_t file = openmc::file_open(filename, 'w');
  if (mode == "empty_attribute") {
    const hsize_t dims[] {0};
    openmc::write_attr(
      file, 1, dims, "test_empty_attribute", H5T_NATIVE_INT, nullptr);
    openmc::file_close(file);
    const hid_t reopened = openmc::file_open(filename, 'r');
    if (!openmc::attribute_exists(reopened, "test_empty_attribute")) {
      openmc::file_close(reopened);
      return 1;
    }
    const auto shape =
      openmc::attribute_shape(reopened, "test_empty_attribute");
    openmc::file_close(reopened);
    return shape.size() == 1 && shape[0] == 0 ? 0 : 1;
  }
  if (mode == "attribute") {
    // A null buffer is invalid for an attribute with a scalar dataspace.
    openmc::write_attr(
      file, 0, nullptr, "test_attribute", H5T_NATIVE_INT, nullptr);
  } else {
    // The memory selection and dataset have different numbers of elements.
    const hsize_t memory_dims[] {2};
    const hsize_t file_dims[] {1};
    const hid_t space = H5Screate_simple(1, memory_dims, nullptr);
    const int values[] {1, 2};
    openmc::write_dataset_lowlevel(
      file, 1, file_dims, "test_dataset", H5T_NATIVE_INT, space, false, values);
    H5Sclose(space);
  }
  openmc::file_close(file);
  // Reaching this point means the failure was not propagated.
  return 0;
}
