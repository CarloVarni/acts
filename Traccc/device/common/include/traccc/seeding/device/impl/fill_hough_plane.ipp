// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "detray/geometry/tracking_surface.hpp"
#include "traccc/device/global_index.hpp"
#include "traccc/seeding/device/impl/hough_seeding_utilities.ipp"
#include "vecmem/memory/device_atomic_ref.hpp"

namespace traccc::device {

struct hough_phi_bin_range {
  unsigned int first;
  unsigned int last;
};

TRACCC_HOST_DEVICE inline hough_phi_bin_range hough_phi_bins(
    scalar left_ht, scalar right_ht, scalar min_phi, scalar max_phi,
    unsigned int n_rows) {
  if (left_ht > right_ht) {
    std::swap(left_ht, right_ht);
  }
  if (left_ht < min_phi || right_ht > max_phi) {
    return {0u, 0u};
  }

  const unsigned int first = quant(min_phi, max_phi, n_rows, left_ht);
  unsigned int last = quant(min_phi, max_phi, n_rows, right_ht) + 1;
  if (last > n_rows) {
    last = n_rows;
  }
  assert(last >= first);
  return {first, last};
}

template <typename T>
TRACCC_HOST_DEVICE inline void fill_hough_plane(
    const global_index_t globalIndex, const global_index_t n_wedges,
    const global_index_t n_cols, const global_index_t n_rows,
    const edm::spacepoint_collection::const_view::size_type n_spacepoints,
    const vecmem::data::vector_view<const unsigned long long>&
        spacepoint_wedge_association_view,
    const vecmem::data::vector_view<const unsigned long long>&
        spacepoint_detector_id_view,
    const vecmem::data::vector_view<const scalar>& spacepoint_r_view,
    const vecmem::data::vector_view<const scalar>& spacepoint_phi_view,
    const vecmem::data::vector_view<const scalar>& spacepoint_bfield_z_view,
    const vecmem::data::vector_view<const scalar>& edges_x_view,
    const vecmem::data::vector_view<const scalar>& edges_y_view,
    vecmem::data::vector_view<unsigned long long>& bins_view) {
  if (globalIndex >= n_spacepoints) {
    return;
  }

  const vecmem::device_vector<const unsigned long long>
      spacepoint_wedge_association(spacepoint_wedge_association_view);
  const vecmem::device_vector<const unsigned long long> spacepoint_detector_id(
      spacepoint_detector_id_view);
  const vecmem::device_vector<const scalar> spacepoint_r(spacepoint_r_view);
  const vecmem::device_vector<const scalar> spacepoint_phi(spacepoint_phi_view);
  const vecmem::device_vector<const scalar> spacepoint_bfield_z(
      spacepoint_bfield_z_view);
  vecmem::device_vector<unsigned long long> bins(bins_view);

  // skip if it does not contribute
  if (spacepoint_wedge_association[globalIndex] == 0ULL) {
    return;
  }

  const vecmem::device_vector<const scalar> edges_x(edges_x_view);
  const vecmem::device_vector<const scalar> edges_y(edges_y_view);
  const scalar min_phi = edges_y[0];
  const scalar max_phi = edges_y[n_rows];

  unsigned long long slice = spacepoint_wedge_association[globalIndex];
  const unsigned long long layer_bit = spacepoint_detector_id[globalIndex];

  // Fill the planes

  // reuse the computation of the transform from the previous bin (right ->
  // left edge)
  scalar left_ht =
      transform(edges_x[0], spacepoint_r[globalIndex],
                spacepoint_phi[globalIndex], spacepoint_bfield_z[globalIndex]);

  for (unsigned int x_idx(0); x_idx < n_cols; ++x_idx) {
    const scalar right_ht = transform(
        edges_x[x_idx + 1], spacepoint_r[globalIndex],
        spacepoint_phi[globalIndex], spacepoint_bfield_z[globalIndex]);
    const auto [first, last] =
        hough_phi_bins(left_ht, right_ht, min_phi, max_phi, n_rows);
    left_ht = right_ht;
    if (last == first) {
      continue;
    }
    const unsigned int diff_phi = last - first;

    // loop on wedges
    for (unsigned int wedge_idx(0); wedge_idx < n_wedges; ++wedge_idx) {
      if ((slice & (1ULL << wedge_idx)) == 0ULL) {
        continue;
      }
      const unsigned int offset = wedge_idx * n_cols * n_rows + x_idx * n_rows;

      if (diff_phi < n_rows / 2) {
        for (unsigned int y_idx(first); y_idx < last; ++y_idx) {
          vecmem::device_atomic_ref<unsigned long long> a2(
              bins[offset + y_idx]);
          a2.fetch_or(layer_bit);
        }
      } else {
        for (unsigned int y_idx(0); y_idx < first; ++y_idx) {
          vecmem::device_atomic_ref<unsigned long long> a2(
              bins[offset + y_idx]);
          a2.fetch_or(layer_bit);
        }
        for (unsigned int y_idx(last); y_idx < n_rows; ++y_idx) {
          vecmem::device_atomic_ref<unsigned long long> a2(
              bins[offset + y_idx]);
          a2.fetch_or(layer_bit);
        }
      }  // checks on diff_phi
    }  // loop on planes
  }  // loop on x bins
}

}  // namespace traccc::device
