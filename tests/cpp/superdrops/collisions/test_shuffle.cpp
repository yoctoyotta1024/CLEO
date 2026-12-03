/*
 * Copyright (c) 2026 MPI-M, Clara Bayley
 *
 * ----- CLEO -----
 * File: test_shuffle.cpp
 * Project: collisions
 * Created Date: Tuesday 1st December 2026
 * Author: Harshada Balasubramanian
 * Additional Contributors:
 * -----
 * License: BSD 3-Clause "New" or "Revised" License
 * https://opensource.org/licenses/BSD-3-Clause
 * -----
 * File Description:
 * unit tests of the Fisher-Yates shuffle of super-droplets (shuffle_supers).
 */

#include <gtest/gtest.h>

#include <Kokkos_Core.hpp>
#include <algorithm>
#include <numeric>
#include <span>
#include <vector>

#include "superdrops/collisions/shuffle.hpp"
#include "superdrops/kokkosaliases_sd.hpp"

/* shuffles supers once with one Kokkos team, like DoCollisions does for one gridbox */
void shuffle_once(const viewd_supers supers, const uint64_t seed) {
  const auto genpool = GenRandomPool(seed);
  Kokkos::parallel_for(
      "shuffle_once", TeamPolicy(1, Kokkos::AUTO()),
      KOKKOS_LAMBDA(const TeamMember& team_member) {
        shuffle_supers(team_member, supers, genpool);
      });
  Kokkos::fence();
}

/* returns nsupers super-droplets with sdIds 0, 1, ..., nsupers-1 */
viewd_supers make_supers(const size_t nsupers) {
  const auto supers = viewd_supers("supers", nsupers);
  const auto h_supers = Kokkos::create_mirror_view(supers);
  auto id = size_t{0};
  for (auto& superdrop : std::span(h_supers.data(), nsupers)) {
    superdrop.sdId.value = id++;
  }
  Kokkos::deep_copy(supers, h_supers);
  return supers;
}

TEST(ShuffleSupers, EmptyView) {
  const auto supers = make_supers(0);
  shuffle_once(supers, 1);
  EXPECT_EQ(supers.extent(0), 0);
}

TEST(ShuffleSupers, SingleElement) {
  const auto supers = make_supers(1);

  shuffle_once(supers, 1);

  const auto h_supers = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), supers);
  EXPECT_EQ(supers.extent(0), 1);
  EXPECT_EQ(h_supers(0).sdId.get_value(), 0);
}

TEST(ShuffleSupers, NoNewOrLostDroplets) {
  const auto nsupers = size_t{10};
  const auto supers = make_supers(nsupers);

  shuffle_once(supers, 1);

  const auto h_supers = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), supers);
  auto ids = std::vector<size_t>{};
  for (const auto& superdrop : std::span(h_supers.data(), nsupers)) {
    ids.push_back(superdrop.sdId.get_value());
  }
  std::ranges::sort(ids);

  auto expected_ids = std::vector<size_t>(nsupers);
  std::iota(expected_ids.begin(), expected_ids.end(), 0);
  EXPECT_EQ(ids, expected_ids);
}
