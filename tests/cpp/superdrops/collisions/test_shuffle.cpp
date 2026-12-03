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
 * unit tests of the shuffling of super-droplets (shuffle_supers).
 */

#include <gtest/gtest.h>

#include <Kokkos_Core.hpp>
#include <algorithm>
#include <map>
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

/* shuffles each block of block_size consecutive supers with its own Kokkos team, like
DoCollisions does for each gridbox */
void shuffle_blocks(const viewd_supers supers, const size_t block_size, const uint64_t seed) {
  const auto genpool = GenRandomPool(seed);
  const auto nblocks = supers.extent(0) / block_size;
  Kokkos::parallel_for(
      "shuffle_blocks", TeamPolicy(nblocks, Kokkos::AUTO()),
      KOKKOS_LAMBDA(const TeamMember& team_member) {
        const auto start = static_cast<size_t>(team_member.league_rank()) * block_size;
        const auto block = Kokkos::subview(supers, kkpair_size_t{start, start + block_size});
        shuffle_supers(team_member, block, genpool);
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

/* returns the sdIds of supers in the order they are in supers */
std::vector<size_t> get_ids(const viewd_supers supers) {
  const auto h_supers = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), supers);
  auto ids = std::vector<size_t>{};
  for (const auto& superdrop : std::span(h_supers.data(), h_supers.extent(0))) {
    ids.push_back(superdrop.sdId.get_value());
  }
  return ids;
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

  auto ids = get_ids(supers);
  std::ranges::sort(ids);

  auto expected_ids = std::vector<size_t>(nsupers);
  std::iota(expected_ids.begin(), expected_ids.end(), 0);
  EXPECT_EQ(ids, expected_ids);
}

TEST(ShuffleSupers, SubviewOnlyShufflesItself) {
  const auto nsupers = size_t{10};
  const auto supers = make_supers(nsupers);
  const auto subview = Kokkos::subview(supers, kkpair_size_t{3, 7});

  shuffle_once(subview, 1);

  /* after sorting only [3, 7), all sdIds must be back in order 0, 1, ..., 9 */
  auto ids = get_ids(supers);
  std::sort(ids.begin() + 3, ids.begin() + 7);

  auto expected_ids = std::vector<size_t>(nsupers);
  std::iota(expected_ids.begin(), expected_ids.end(), 0);
  EXPECT_EQ(ids, expected_ids);
}

TEST(ShuffleStatistics, AllOrdersEquallyLikely) {
  const auto nsupers = size_t{3};      // 3! = 6 possible orders
  const auto norders = size_t{6};
  const auto nshuffles = size_t{300};  // each order expected 50 times
  const auto supers = make_supers(nsupers * nshuffles);

  shuffle_blocks(supers, nsupers, 1);

  /* count how often each order of the original positions (sdId % nsupers) occurs */
  auto counts = std::map<std::vector<size_t>, size_t>{};
  auto order = std::vector<size_t>{};
  for (const auto id : get_ids(supers)) {
    order.push_back(id % nsupers);
    if (order.size() == nsupers) {
      ++counts[order];
      order.clear();
    }
  }
  EXPECT_EQ(counts.size(), norders);

  /* chi-square statistic of the observed counts compared to the expected count of each order */
  const auto expected = static_cast<double>(nshuffles) / norders;
  auto chi2 = 0.0;
  for (const auto& [order, count] : counts) {
    chi2 += (count - expected) * (count - expected) / expected;
  }

  /* critical value for 5 degrees of freedom and alpha = 0.001: scipy.stats.chi2.ppf(0.999, 5) */
  EXPECT_LT(chi2, 20.52);
}
