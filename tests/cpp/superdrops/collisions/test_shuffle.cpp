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

TEST(ShuffleSupers, EmptyView) {
  const auto supers = viewd_supers("supers", 0);
  shuffle_once(supers, 1);
  EXPECT_EQ(supers.extent(0), 0);
}

TEST(ShuffleSupers, SingleElement) {
  const auto supers = viewd_supers("supers", 1);
  const auto h_supers = Kokkos::create_mirror_view(supers);
  h_supers(0).set_xi(7);
  Kokkos::deep_copy(supers, h_supers);

  shuffle_once(supers, 1);

  Kokkos::deep_copy(h_supers, supers);
  EXPECT_EQ(supers.extent(0), 1);
  EXPECT_EQ(h_supers(0).get_xi(), 7);
}
