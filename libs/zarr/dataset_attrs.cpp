/*
 * Copyright (c) 2026 MPI-M, Clara Bayley
 *
 *
 * ----- CLEO -----
 * File: dataset_attrs.cpp
 * Project: zarr
 * Created Date: Monday 30th November 2026
 * Author: Clara Bayley (CB)
 * Additional Contributors:
 * -----
 * License: BSD 3-Clause "New" or "Revised" License
 * https://opensource.org/licenses/BSD-3-Clause
 * -----
 * File Description:
 * Functions for the global attributes of any generic CLEO dataset
 * (i.e. the contents of its .zattrs file) which record when the dataset was created,
 * the configuration used to create it and the values of the constants in cleoconstants.hpp.
 */

#include "./dataset_attrs.hpp"

#include <yaml-cpp/yaml.h>

#include <chrono>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace {

/* ordered list of (key, JSON value) pairs; order is the order attributes appear in .zattrs */
using Attributes = std::vector<std::pair<std::string, std::string>>;

/* returns string with characters escaped as required inside a JSON string */
std::string json_escape(const std::string_view str) {
  std::ostringstream out;
  for (const char c : str) {
    switch (c) {
      case '"':
        out << "\\\"";
        break;
      case '\\':
        out << "\\\\";
        break;
      case '\n':
        out << "\\n";
        break;
      case '\r':
        out << "\\r";
        break;
      case '\t':
        out << "\\t";
        break;
      default:
        if (static_cast<unsigned char>(c) < 0x20) {  // other control characters
          out << "\\u" << std::hex << std::setw(4) << std::setfill('0')
              << static_cast<int>(static_cast<unsigned char>(c)) << std::dec;
        } else {
          out << c;
        }
    }
  }
  return out.str();
}

std::string json_string(const std::string_view str) { return "\"" + json_escape(str) + "\""; }

/* returns JSON number for a floating point value using the fewest significant digits (at least 15)
that convert back to exactly the same double, e.g. 0.1 rather than 0.10000000000000001.
NaN and +/-infinity aren't valid JSON, but are written as NaN/Infinity/-Infinity, which Python's
json module (and therefore zarr and xarray) reads */
std::string json_number(const double value) {
  if (std::isnan(value)) {
    return "NaN";
  }
  if (std::isinf(value)) {
    return value > 0 ? "Infinity" : "-Infinity";
  }

  constexpr auto min_digits = std::numeric_limits<double>::digits10;      // 15
  constexpr auto max_digits = std::numeric_limits<double>::max_digits10;  // 17
  std::string str;
  for (auto digits = min_digits; digits <= max_digits; ++digits) {
    std::ostringstream out;
    out << std::setprecision(digits) << value;
    str = out.str();
    // strtod (unlike stod) doesn't throw if rounding to fewer digits overflows to infinity
    if (std::strtod(str.c_str(), nullptr) == value) {
      break;
    }
  }
  return str;
}

template <std::integral T>
std::string json_number(const T value) {
  return std::to_string(value);
}

/* returns JSON value of a YAML scalar. Quoted YAML scalars (which yaml-cpp tags with "!") are
always strings, otherwise the scalar is written as an integer, float or bool if it can be
interpreted as one (in that order), else as a string */
std::string yaml_scalar_to_json(const YAML::Node& node) {
  if (node.Tag() == "!") {
    return json_string(node.Scalar());
  }

  std::int64_t ivalue;
  if (YAML::convert<std::int64_t>::decode(node, ivalue)) {
    return json_number(ivalue);
  }

  double dvalue;
  if (YAML::convert<double>::decode(node, dvalue)) {
    return json_number(dvalue);
  }

  bool bvalue;
  if (YAML::convert<bool>::decode(node, bvalue)) {
    return json_string(bvalue ? "true" : "false");  // NetCDF has no boolean attribute type
  }

  return json_string(node.Scalar());
}

/* adds the YAML node to attributes with key "prefix". Maps are flattened into keys
"prefix.key", sequences of scalars become JSON lists, and any other sequence is flattened into
keys "prefix.0", "prefix.1", etc. A YAML null (e.g. an empty entry) is written as the string
"null" because Xarray can't write a None-valued attribute to NetCDF */
void flatten_yaml(const YAML::Node& node, const std::string& prefix, Attributes& attrs) {
  switch (node.Type()) {
    case YAML::NodeType::Map:
      for (const auto& keyvalue : node) {
        flatten_yaml(keyvalue.second, prefix + "." + keyvalue.first.as<std::string>(), attrs);
      }
      break;

    case YAML::NodeType::Sequence: {
      auto is_all_scalars = true;
      for (const auto& element : node) {
        is_all_scalars = is_all_scalars && element.IsScalar();
      }

      if (is_all_scalars) {
        std::string list = "[";
        for (std::size_t i = 0; i < node.size(); ++i) {
          list += (i > 0 ? ", " : "") + yaml_scalar_to_json(node[i]);
        }
        attrs.emplace_back(prefix, list + "]");
      } else {
        for (std::size_t i = 0; i < node.size(); ++i) {
          flatten_yaml(node[i], prefix + "." + std::to_string(i), attrs);
        }
      }
      break;
    }

    case YAML::NodeType::Scalar:
      attrs.emplace_back(prefix, yaml_scalar_to_json(node));
      break;

    case YAML::NodeType::Null:
      attrs.emplace_back(prefix, json_string("null"));
      break;

    case YAML::NodeType::Undefined:
      break;
  }
}

/* returns the current time in UTC in ISO 8601 format, e.g. "2026-11-30T14:58:03Z" */
std::string current_utc_time() {
  const auto now = std::chrono::system_clock::to_time_t(std::chrono::system_clock::now());
  std::tm utc{};
  gmtime_r(&now, &utc);  // POSIX thread-safe version of std::gmtime

  std::ostringstream out;
  out << std::put_time(&utc, "%Y-%m-%dT%H:%M:%SZ");
  return out.str();
}

/* adds the value of every constant in cleoconstants.hpp to attributes with key
"<namespace>.<name>". NOTE: a constant added to cleoconstants.hpp must also be added here */
void add_cleoconstants(Attributes& attrs) {
#define CLEO_CONSTANT_ATTR(ns, name) attrs.emplace_back(#ns "." #name, json_number(ns::name))

  CLEO_CONSTANT_ATTR(dimmed_constants, G);
  CLEO_CONSTANT_ATTR(dimmed_constants, RGAS_UNIV);
  CLEO_CONSTANT_ATTR(dimmed_constants, MR_WATER);
  CLEO_CONSTANT_ATTR(dimmed_constants, MR_DRY);
  CLEO_CONSTANT_ATTR(dimmed_constants, RGAS_DRY);
  CLEO_CONSTANT_ATTR(dimmed_constants, RGAS_V);
  CLEO_CONSTANT_ATTR(dimmed_constants, LATENT_V);
  CLEO_CONSTANT_ATTR(dimmed_constants, CP_DRY);
  CLEO_CONSTANT_ATTR(dimmed_constants, CP_V);
  CLEO_CONSTANT_ATTR(dimmed_constants, C_L);
  CLEO_CONSTANT_ATTR(dimmed_constants, RHO_L);
  CLEO_CONSTANT_ATTR(dimmed_constants, DYNVISC);
  CLEO_CONSTANT_ATTR(dimmed_constants, RHO_SOL);
  CLEO_CONSTANT_ATTR(dimmed_constants, MR_SOL);
  CLEO_CONSTANT_ATTR(dimmed_constants, IONIC);
  CLEO_CONSTANT_ATTR(dimmed_constants, SURFSIGMA);
  CLEO_CONSTANT_ATTR(dimmed_constants, RAINDROP_RADIUS);
  CLEO_CONSTANT_ATTR(dimmed_constants, CLOUDDROP_RADIUS);

  CLEO_CONSTANT_ATTR(dimless_constants, W0);
  CLEO_CONSTANT_ATTR(dimless_constants, TIME0);
  CLEO_CONSTANT_ATTR(dimless_constants, COORD0);
  CLEO_CONSTANT_ATTR(dimless_constants, VOL0);
  CLEO_CONSTANT_ATTR(dimless_constants, CP0);
  CLEO_CONSTANT_ATTR(dimless_constants, MR0);
  CLEO_CONSTANT_ATTR(dimless_constants, R0);
  CLEO_CONSTANT_ATTR(dimless_constants, P0);
  CLEO_CONSTANT_ATTR(dimless_constants, TEMP0);
  CLEO_CONSTANT_ATTR(dimless_constants, RHO0);
  CLEO_CONSTANT_ATTR(dimless_constants, MASS0);
  CLEO_CONSTANT_ATTR(dimless_constants, MASS0grams);
  CLEO_CONSTANT_ATTR(dimless_constants, F0);
  CLEO_CONSTANT_ATTR(dimless_constants, Mr_ratio);
  CLEO_CONSTANT_ATTR(dimless_constants, Cp_dry);
  CLEO_CONSTANT_ATTR(dimless_constants, Cp_v);
  CLEO_CONSTANT_ATTR(dimless_constants, C_l);
  CLEO_CONSTANT_ATTR(dimless_constants, Latent_v);
  CLEO_CONSTANT_ATTR(dimless_constants, Rgas_dry);
  CLEO_CONSTANT_ATTR(dimless_constants, Rgas_v);
  CLEO_CONSTANT_ATTR(dimless_constants, Rho_l);
  CLEO_CONSTANT_ATTR(dimless_constants, Rho_sol);
  CLEO_CONSTANT_ATTR(dimless_constants, Mr_sol);
  CLEO_CONSTANT_ATTR(dimless_constants, IONIC);
  CLEO_CONSTANT_ATTR(dimless_constants, surfconst);
  CLEO_CONSTANT_ATTR(dimless_constants, raindrop_radius);
  CLEO_CONSTANT_ATTR(dimless_constants, clouddrop_radius);

  CLEO_CONSTANT_ATTR(LIMITVALUES, uintmax);
  CLEO_CONSTANT_ATTR(LIMITVALUES, uint64_t_max);
  CLEO_CONSTANT_ATTR(LIMITVALUES, oob_gbxindex);
  CLEO_CONSTANT_ATTR(LIMITVALUES, llim);
  CLEO_CONSTANT_ATTR(LIMITVALUES, ulim);

#undef CLEO_CONSTANT_ATTR
}

/* basic attributes which every CLEO dataset has */
Attributes basic_attributes() {
  return Attributes{
      {"creator", json_string("Clara Bayley and Co-Developers")},
      {"title",
       json_string("Dataset from CLEO is Xarray and NetCDF4 compatible Zarr Group of Arrays")},
      {"created", json_string(current_utc_time())},
  };
}

/* returns attributes as a JSON object with one attribute per line */
std::string attributes_to_json(const Attributes& attrs) {
  std::string json = "{";
  for (std::size_t i = 0; i < attrs.size(); ++i) {
    json += (i > 0 ? ",\n" : "\n") + std::string("  ") + json_string(attrs[i].first) + ": " +
            attrs[i].second;
  }
  return json + "\n}";
}

}  // namespace

std::string dataset_attributes_json(const std::filesystem::path config_filename) {
  auto attrs = basic_attributes();
  attrs.emplace_back("config_filename",
                     json_string(std::filesystem::absolute(config_filename).string()));

  const YAML::Node config = YAML::LoadFile(std::string{config_filename});
  flatten_yaml(config, "config", attrs);
  add_cleoconstants(attrs);

  return attributes_to_json(attrs);
}
