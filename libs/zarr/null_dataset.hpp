/*
 * Copyright (c) 2024 MPI-M, Clara Bayley
 *
 *
 * ----- CLEO -----
 * File: null_dataset.hpp
 * Project: zarr
 * Created Date: Monday 30th November 2026
 * Author: Clara Bayley (CB)
 * Additional Contributors:
 * -----
 * License: BSD 3-Clause "New" or "Revised" License
 * https://opensource.org/licenses/BSD-3-Clause
 * -----
 * File Description:
 * A dataset which satisfies the same (duck-typed) interface as SimpleDataset and
 * CollectiveDataset but does nothing, for use in place of a dataset where no output
 * is required (e.g. for testing or benchmarking parts of CLEO that otherwise require a
 * dataset type). Querying or setting the dataset's dimensions is harmless and does
 * nothing, but any attempt to actually use a NullDataset as an output dataset -- i.e.
 * to create an array in it or write data to one -- throws a std::runtime_error.
 */

#ifndef LIBS_ZARR_NULL_DATASET_HPP_
#define LIBS_ZARR_NULL_DATASET_HPP_

#include <Kokkos_Core.hpp>
#include <filesystem>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "zarr/variable_metadata.hpp"
#include "zarr/xarray_zarr_array.hpp"

/**
 * @brief A dataset which compiles and behaves like SimpleDataset / CollectiveDataset but
 * never actually creates arrays or writes data anywhere.
 *
 * NullDataset exists to be used as a drop-in replacement wherever a "Dataset" template
 * parameter is expected (e.g. as the Dataset passed to observers) but no real output is
 * wanted. Its bookkeeping functions (constructing it, getting/setting dimensions, setting
 * a decomposition) do nothing and never fail. Its functions for actually creating an array
 * or writing to one, however, always throw a std::runtime_error.
 *
 * @tparam Store The type of the store object a "real" dataset of this shape would use.
 * NullDataset never constructs or uses an object of this type -- it only appears in the
 * (never-returned) return type of NullDataset's create_array-like functions so that
 * NullDataset has the same shape as SimpleDataset<Store> / CollectiveDataset<Store, ...>.
 */
template <typename Store>
class NullDataset {
 private:
  /**
   * @brief Throws a runtime error reporting that a NullDataset was used as an output
   * dataset.
   *
   * @param funcname The name of the function that was called, for the error message.
   */
  [[noreturn]] void fail(const std::string_view funcname) const {
    throw std::runtime_error(
        "NullDataset cannot be used as an output dataset (called " + std::string(funcname) +
        ") -- use SimpleDataset or CollectiveDataset if you actually want output to be written.");
  }

 public:
  /**
   * @brief Constructs a NullDataset. Does nothing with its arguments: they exist only so
   * that NullDataset can be constructed with the same arguments as SimpleDataset or
   * CollectiveDataset.
   *
   * @param store Unused.
   */
  explicit NullDataset(Store& store) {}

  /**
   * @brief Does nothing and always returns 0.
   *
   * @param dimname Unused.
   * @return Always 0.
   */
  size_t get_dimension(const std::string& dimname) const { return 0; }

  /**
   * @brief Does nothing.
   *
   * @param dim Unused.
   */
  void set_dimension(const std::pair<std::string, size_t>& dim) const {}

  /**
   * @brief Does nothing. Exists so that NullDataset can stand in for CollectiveDataset,
   * which requires setting a domain decomposition before writing output.
   *
   * @tparam Decomposition The type of the domain decomposition.
   * @param decomposition Unused.
   */
  template <typename Decomposition>
  void set_decomposition(const Decomposition decomposition) const {}

  /**
   * @brief Does nothing. Exists so that NullDataset can stand in for CollectiveDataset,
   * which requires setting the maximum number of superdroplets before writing output.
   *
   * @param max_superdroplets Unused.
   */
  void set_max_superdroplets(const unsigned int max_superdroplets) const {}

  /**
   * @brief Always throws: creating an array means using the dataset for output.
   *
   * @tparam T The data type of the array.
   */
  template <typename T>
  XarrayZarrArray<Store, T> create_array(const VariableMetadata& meta,
                                         const std::vector<size_t>& chunkshape,
                                         const std::vector<std::string>& dimnames) const {
    fail("create_array");
  }

  /**
   * @brief Always throws: creating a coordinate array means using the dataset for output.
   *
   * @tparam T The data type of the coordinate array.
   */
  template <typename T>
  XarrayZarrArray<Store, T> create_coordinate_array(const VariableMetadata& meta,
                                                    const size_t chunksize,
                                                    const size_t dimsize) const {
    fail("create_coordinate_array");
  }

  /**
   * @brief Always throws: creating a ragged array means using the dataset for output.
   *
   * @tparam T The data type of the array.
   */
  template <typename T>
  XarrayZarrArray<Store, T> create_ragged_array(const VariableMetadata& meta,
                                                const std::vector<size_t>& chunkshape,
                                                const std::vector<std::string>& dimnames,
                                                const std::string_view sampledimname) const {
    fail("create_ragged_array");
  }

  /**
   * @brief Always throws: creating a raggedcount array means using the dataset for output.
   *
   * @tparam T The data type of the array.
   */
  template <typename T>
  XarrayZarrArray<Store, T> create_raggedcount_array(const VariableMetadata& meta,
                                                     const std::vector<size_t>& chunkshape,
                                                     const std::vector<std::string>& dimnames,
                                                     const std::string_view sampledimname) const {
    fail("create_raggedcount_array");
  }

  /** @brief Always throws: writing an array's shape means using the dataset for output. */
  template <typename T>
  void write_arrayshape(XarrayZarrArray<Store, T>& xzarr) const {
    fail("write_arrayshape");
  }

  /** @brief Always throws: writing an array's shape means using the dataset for output. */
  template <typename T>
  void write_arrayshape(const std::shared_ptr<XarrayZarrArray<Store, T>> xzarr_ptr) const {
    fail("write_arrayshape");
  }

  /** @brief Always throws: writing a ragged array's shape means using the dataset for output. */
  template <typename T>
  void write_ragged_arrayshape(XarrayZarrArray<Store, T>& xzarr) const {
    fail("write_ragged_arrayshape");
  }

  /** @brief Always throws: writing to an array means using the dataset for output. */
  template <typename T>
  void write_to_array(XarrayZarrArray<Store, T>& xzarr,
                      const typename Buffer<T>::viewh_buffer h_data) const {
    fail("write_to_array");
  }

  /** @brief Always throws: writing to an array means using the dataset for output. */
  template <typename T>
  void write_to_array(const std::shared_ptr<XarrayZarrArray<Store, T>> xzarr_ptr,
                      const typename Buffer<T>::viewh_buffer h_data) const {
    fail("write_to_array");
  }

  /** @brief Always throws: writing to an array means using the dataset for output. */
  template <typename T>
  void write_to_array(const std::shared_ptr<XarrayZarrArray<Store, T>> xzarr_ptr,
                      const T data) const {
    fail("write_to_array");
  }

  /** @brief Always throws: writing to a ragged array means using the dataset for output. */
  template <typename T>
  void write_to_ragged_array(XarrayZarrArray<Store, T>& xzarr,
                             const typename Buffer<T>::viewh_buffer h_data) const {
    fail("write_to_ragged_array");
  }
};

#endif  // LIBS_ZARR_NULL_DATASET_HPP_
