/*
 * Copyright (c) 2026 MPI-M, Clara Bayley
 *
 *
 * ----- CLEO -----
 * File: nullstore.hpp
 * Project: zarr
 * Created Date: Monday 30th November 2026
 * Author: Clara Bayley (CB)
 * Additional Contributors:
 * -----
 * License: BSD 3-Clause "New" or "Revised" License
 * https://opensource.org/licenses/BSD-3-Clause
 * -----
 * File Description:
 * A store which satisfies the same (duck-typed) interface as FSStore but never actually
 * writes anything anywhere. Companion to NullDataset (see null_dataset.hpp), you can pass a
 * NullStore wherever a "Store" is expected (e.g. NullDataset<NullStore>).
 */

#ifndef LIBS_ZARR_NULLSTORE_HPP_
#define LIBS_ZARR_NULLSTORE_HPP_

#include <cstdint>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>

#include "zarr/store_accessor.hpp"

/**
 * @brief A store which compiles and behaves like FSStore but never actually writes data
 * anywhere.
 *
 * `store[key]` is harmless (it just returns a StoreAccessor, same as for FSStore), but
 * actually assigning to it -- i.e. anything that ends up calling write() -- throws a
 * std::runtime_error.
 */
class NullStore {
 public:
  NullStore() {}

  /**
   * @brief Operator to use a StoreAccessor to write values under a given key. Harmless by
   * itself: nothing happens until the returned StoreAccessor is actually assigned to.
   *
   * @param key The key for which the StoreAccessor is accessed.
   * @return A StoreAccessor object associated with the specified key.
   */
  StoreAccessor<NullStore> operator[](const std::string_view key) { return {*this, key}; }

  /**
   * @brief Always throws: writing data to the store means using it for output.
   *
   * @param key Unused.
   * @param buffer Unused.
   * @return Never returns.
   */
  bool write(const std::string_view key, const std::span<const uint8_t> buffer) const {
    throw std::runtime_error("NullStore cannot be used to write output (called write() for key '" +
                             std::string(key) +
                             "') -- use FSStore if you actually want output to be written.");
  }
};

#endif  // LIBS_ZARR_NULLSTORE_HPP_
