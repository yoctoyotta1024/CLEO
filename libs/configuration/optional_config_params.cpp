/*
 * Copyright (c) 2024 MPI-M, Clara Bayley
 *
 *
 * ----- CLEO -----
 * File: optional_config_params.cpp
 * Project: configuration
 * Created Date: Friday 13th October 2023
 * Author: Clara Bayley (CB)
 * Additional Contributors:
 * -----
 * License: BSD 3-Clause "New" or "Revised" License
 * https://opensource.org/licenses/BSD-3-Clause
 * -----
 * File Description:
 * Functions involved in reading optional configuration parameters from a config file.
 */

#include "configuration/optional_config_params.hpp"

/* Converts a whole number of seconds into the ISO8601 duration string YAC's yac_cdef_field
 * expects (e.g. 30.0 -> "PT30S"). Throws error if timestep isn't integer value rather than
 * silently truncating, since a fractional COUPLTSTEP would otherwise desync CLEO's
 * own coupling cadence from what it tells YAC.
 */
std::string config_iso8601_seconds_string(const double seconds) {
  if (!std::isfinite(seconds) || seconds <= 0.0) {
    throw std::invalid_argument("COUPLTSTEP must be a finite, positive number of seconds");
  }

  if (static_cast<double>(std::numeric_limits<size_t>::max()) < seconds) {
    throw std::invalid_argument("COUPLTSTEP is too large to be represented as a size_t");
  }

  const double rounded = std::round(seconds);
  constexpr double tol = 1e-6;
  if (std::abs(seconds - rounded) > tol) {
    throw std::invalid_argument(
        "COUPLTSTEP = " + std::to_string(seconds) +
        "s is not a whole number of seconds; yac_cdef_field's timestep here only supports "
        "integer seconds (e.g. \"PT30S\")");
  }
  return "PT" + std::to_string(static_cast<size_t>(rounded)) + "S";
}

/* read configuration file given by config_filename to set members of required configuration */
OptionalConfigParams::OptionalConfigParams(const std::filesystem::path config_filename) {
  const YAML::Node config = YAML::LoadFile(config_filename.string());

  if (config["kokkos_settings"]) {
    set_kokkos_settings(config);
  }
  print_kokkos_settings();

  if (config["yac_settings"]) {
    yac_settings.set_params(config);
    yac_settings.print_params();
  }

  if (config["microphysics"]) {
    set_microphysics(config);
  }

  if (config["initsupers"]) {
    set_initsupers(config);
  }

  if (config["coupled_dynamics"]) {
    set_coupled_dynamics(config);
  }

  if (config["boundary_conditions"]) {
    set_boundary_conditions(config);
  }

  if (config["python_bindings"]) {
    set_python_bindings(config);
  }
}

void OptionalConfigParams::set_kokkos_settings(const YAML::Node& config) {
  const YAML::Node node = config["kokkos_settings"];

  if (node["num_threads"]) {
    kokkos_settings.kokkos_initialization_settings.set_num_threads(node["num_threads"].as<int>());
    kokkos_settings.is_default = false;
  }

  if (node["device_id"]) {
    kokkos_settings.kokkos_initialization_settings.set_device_id(node["device_id"].as<int>());
    kokkos_settings.is_default = false;
  }

  if (node["map_device_id_by"]) {
    kokkos_settings.kokkos_initialization_settings.set_map_device_id_by(
        node["map_device_id_by"].as<std::string>());
    kokkos_settings.is_default = false;
  }
}

void OptionalConfigParams::print_kokkos_settings() const {
  std::cout << "\n-------- Kokkos Configuration Parameters --------------"
            << "\nusing default kokkos settings (bool): " << kokkos_settings.is_default;
  if (kokkos_settings.kokkos_initialization_settings.has_num_threads()) {
    std::cout << "\nnum_threads: "
              << kokkos_settings.kokkos_initialization_settings.get_num_threads();
  }
  if (kokkos_settings.kokkos_initialization_settings.has_device_id()) {
    std::cout << "\ndevice_id: " << kokkos_settings.kokkos_initialization_settings.get_device_id();
  }
  if (kokkos_settings.kokkos_initialization_settings.has_map_device_id_by()) {
    std::cout << "\nmap_device_id_by: "
              << kokkos_settings.kokkos_initialization_settings.get_map_device_id_by();
  }
  std::cout << "\n---------------------------------------------------------\n";
}

void OptionalConfigParams::YacSettings::set_params(const YAML::Node& config) {
  const YAML::Node node = config["yac_settings"];

  is_using_yac = true;
  cleo_component_name = node["cleo_component_name"].as<std::string>();
  cleo_grid_name = node["cleo_grid_name"].as<std::string>();
  const auto COUPLTSTEP = config["timesteps"]["COUPLTSTEP"].as<double>();
  field_timestep = config_iso8601_seconds_string(COUPLTSTEP);
  yac_config_file = std::filesystem::path(node["yac_config_file"].as<std::string>());

  if (node["yac_debug_config_file"]) {
    yac_debug_config_file = std::filesystem::path(node["yac_debug_config_file"].as<std::string>());
  }
  if (node["yac_debug_grid_file"]) {
    yac_debug_grid_file = std::filesystem::path(node["yac_debug_grid_file"].as<std::string>());
  }
}

void OptionalConfigParams::YacSettings::print_params() const {
  std::cout << "\n-------- Yac Settings / Initialization Parameters --------------"
            << "\ncleo_component_name: " << cleo_component_name
            << "\ncleo_grid_name: " << cleo_grid_name << "\nfield_timestep: " << field_timestep
            << "\nyac_config_file: " << yac_config_file
            << "\nyac_debug_config_file: " << yac_debug_config_file
            << "\nyac_debug_grid_file: " << yac_debug_grid_file
            << "\n---------------------------------------------------------\n";
}

void OptionalConfigParams::set_microphysics(const YAML::Node& config) {
  const YAML::Node node = config["microphysics"];

  if (node["condensation"]) {
    condensation.set_params(config);
    condensation.print_params();
  }

  if (node["collisions"]) {
    collisions.set_params(config);
    collisions.print_params();
  }

  if (node["coalescence"]) {
    coalescence.set_params(config);
    coalescence.print_params();
  }

  if (node["breakup"]) {
    breakup.set_params(config);
    breakup.print_params();
  }
}

void OptionalConfigParams::set_initsupers(const YAML::Node& config) {
  const auto type = config["initsupers"]["type"].as<std::string>();

  if (type == "frombinary") {
    initsupersfrombinary.set_params(config);
    initsupersfrombinary.print_params();
  } else {
    throw std::invalid_argument("unknown initsupers 'type': " + type);
  }
}

void OptionalConfigParams::set_coupled_dynamics(const YAML::Node& config) {
  const auto type = config["coupled_dynamics"]["type"].as<std::string>();

  if (type == "fromfile") {
    fromfiledynamics.set_params(config);
    fromfiledynamics.print_params();
  } else if (type == "cvode") {
    cvodedynamics.set_params(config);
    cvodedynamics.print_params();
  } else if (type == "yac") {
    if (!yac_settings.is_using_yac) {
      throw std::runtime_error("YAC settings required to use yac coupled dynamics");
    }
    yac_cartesian_dynamics.set_params(config);
    yac_cartesian_dynamics.print_params();
  } else {
    throw std::invalid_argument("unknown coupled_dynamics 'type': " + type);
  }
}

void OptionalConfigParams::set_boundary_conditions(const YAML::Node& config) {
  const auto type = config["boundary_conditions"]["type"].as<std::string>();

  if (type == "addsuperstodomain") {
    addsuperstodomain.set_params(config);
    addsuperstodomain.print_params();
  } else {
    throw std::invalid_argument("unknown boundary_conditions 'type': " + type);
  }
}

void OptionalConfigParams::set_python_bindings(const YAML::Node& config) {
  const YAML::Node node = config["python_bindings"];

  python_bindings.set_params(config);
  python_bindings.print_params();
}

void OptionalConfigParams::CondensationParams::set_params(const YAML::Node& config) {
  const YAML::Node node = config["microphysics"]["condensation"];

  do_alter_thermo = node["do_alter_thermo"].as<bool>();
  maxniters = node["maxniters"].as<size_t>();
  MINSUBTSTEP = node["MINSUBTSTEP"].as<double>();
  rtol = node["rtol"].as<double>();
  atol = node["atol"].as<double>();
}

void OptionalConfigParams::CondensationParams::print_params() const {
  std::cout << "\n-------- Condensation Configuration Parameters --------------"
            << "\ndo_alter_thermo: " << do_alter_thermo << "\nmaxniters: " << maxniters
            << "\nMINSUBSTEP: " << MINSUBTSTEP << "\nrtol: " << rtol << "\natol: " << atol
            << "\n---------------------------------------------------------\n";
}

void OptionalConfigParams::CollisionsParams::set_params(const YAML::Node& config) {
  const YAML::Node node = config["microphysics"]["collisions"];

  if (node["seed"]) {
    seed = node["seed"].as<uint64_t>();
  }

  if (node["constcolleff"]) {
    constcolleff.colleff = node["constcolleff"]["colleff"].as<double>();
  }
}

void OptionalConfigParams::CollisionsParams::print_params() const {
  std::cout << "\n-------- Collisions Configuration Parameters --------------"
            << "\nseed: " << seed << "\nConstCollEff colleff: " << constcolleff.colleff
            << "\n---------------------------------------------------------\n";
}

void OptionalConfigParams::CoalescenceParams::set_params(const YAML::Node& config) {
  const YAML::Node node = config["microphysics"]["coalescence"]["constcoaleff"];
  constcoaleff.coaleff = node["coaleff"].as<double>();
}

void OptionalConfigParams::CoalescenceParams::print_params() const {
  std::cout << "\n-------- Coalescence Configuration Parameters --------------"
            << "\nConstCoalEff coaleff: " << constcoaleff.coaleff
            << "\n---------------------------------------------------------\n";
}

void OptionalConfigParams::BreakupParams::set_params(const YAML::Node& config) {
  const YAML::Node node = config["microphysics"]["breakup"]["constnfrags"];
  constnfrags.nfrags = node["nfrags"].as<double>();
}

void OptionalConfigParams::BreakupParams::print_params() const {
  std::cout << "\n-------- Breakup Configuration Parameters --------------"
            << "\nConstNFrags nfrags: " << constnfrags.nfrags
            << "\n---------------------------------------------------------\n";
}

void OptionalConfigParams::InitSupersFromBinaryParams::set_params(const YAML::Node& config) {
  const YAML::Node node = config["initsupers"];

  if (node["type"].as<std::string>() != "frombinary") {
    throw std::runtime_error("configuration type must be 'frombinary'");
  }

  maxnsupers = config["domain"]["maxnsupers"].as<size_t>();
  initsupers_filename = std::filesystem::path(node["initsupers_filename"].as<std::string>());
  nspacedims = config["domain"]["nspacedims"].as<unsigned int>();
  if (node["initnsupers"]) {
    initnsupers = node["initnsupers"].as<size_t>();
  } else {
    initnsupers = maxnsupers;
  }
}

void OptionalConfigParams::InitSupersFromBinaryParams::print_params() const {
  std::cout << "\n-------- InitSupersFromBinary Configuration Parameters "
               "--------------"
            << "\nmaxnsupers: " << maxnsupers << "\nnspacedims: " << nspacedims
            << "\ninitsupers_filename: " << initsupers_filename << "\ninitnsupers: " << initnsupers
            << "\n---------------------------------------------------------\n";
}

void OptionalConfigParams::FromFileDynamicsParams::set_params(const YAML::Node& config) {
  const YAML::Node node = config["coupled_dynamics"];

  if (node["type"].as<std::string>() != "fromfile") {
    throw std::runtime_error("configuration type must be 'fromfile'");
  }

  /* convert string to std::filesystem::path type */
  auto fspath_from_yaml = [&node](const std::string& key) {
    return std::filesystem::path(node[key].as<std::string>());
  };

  nspacedims = config["domain"]["nspacedims"].as<unsigned int>();
  press = fspath_from_yaml("press");
  temp = fspath_from_yaml("temp");
  qvap = fspath_from_yaml("qvap");
  qcond = fspath_from_yaml("qcond");
  switch (nspacedims) {
    case 3:  // 3-D model
      vvel = fspath_from_yaml("vvel");
      [[fallthrough]];
    case 2:  // 3-D or 2-D model
      uvel = fspath_from_yaml("uvel");
      [[fallthrough]];
    case 1:  // 3-D, 2-D or 1-D model
      wvel = fspath_from_yaml("wvel");
  }
}

void OptionalConfigParams::FromFileDynamicsParams::print_params() const {
  std::cout << "\n-------- FromFileDynamics Configuration Parameters --------------"
            << "\nnspacedims: " << nspacedims << "\npress: " << press << "\ntemp: " << temp
            << "\nqvap: " << qvap << "\nqcond: " << qcond << "\nwvel: " << wvel
            << "\nuvel: " << uvel << "\nvvel: " << vvel
            << "\n---------------------------------------------------------\n";
}

void OptionalConfigParams::CvodeDynamicsParams::set_params(const YAML::Node& config) {
  const YAML::Node node = config["coupled_dynamics"];

  if (node["type"].as<std::string>() != "cvode") {
    throw std::runtime_error("configuration type must be 'cvode'");
  }

  ngbxs = config["domain"]["ngbxs"].as<unsigned int>();
  P_init = node["P_init"].as<double>();
  TEMP_init = node["TEMP_init"].as<double>();
  relh_init = node["relh_init"].as<double>();
  W_avg = node["W_avg"].as<double>();
  TAU_half = node["TAU_half"].as<double>();
  rtol = node["rtol"].as<double>();
  atol = node["atol"].as<double>();
}

void OptionalConfigParams::CvodeDynamicsParams::print_params() const {
  std::cout << "\n-------- CvodeDynamics Configuration Parameters --------------"
            << "\nngbxs: " << ngbxs << "\nP_init: " << P_init << "\nTEMP_init: " << TEMP_init
            << "\nrelh_init: " << relh_init << "\nW_avg: " << W_avg << "\nTAU_half: " << TAU_half
            << "\nrtol: " << rtol << "\natol: " << atol
            << "\n---------------------------------------------------------\n";
}

void OptionalConfigParams::YacCartesianDynamicsParams::set_params(const YAML::Node& config) {
  const YAML::Node node = config["coupled_dynamics"];

  if (node["type"].as<std::string>() != "yac") {
    throw std::runtime_error("configuration type must be 'yac'");
  }

  lower_longitude = node["lower_longitude"].as<double>();
  upper_longitude = node["upper_longitude"].as<double>();
  lower_latitude = node["lower_latitude"].as<double>();
  upper_latitude = node["upper_latitude"].as<double>();
  longitude_to_meters = node["longitude_to_meters"].as<double>();
  latitude_to_meters = node["latitude_to_meters"].as<double>();
}

void OptionalConfigParams::YacCartesianDynamicsParams::print_params() const {
  std::cout << "\n-------- YacCartesianDynamics Configuration Parameters --------------"
            << "\nlower_longitude: " << lower_longitude << "\nupper_longitude: " << upper_longitude
            << "\nlower_latitude: " << lower_latitude << "\nupper_latitude: " << upper_latitude
            << "\nlongitude_to_meters: " << longitude_to_meters
            << "\nlatitude_to_meters: " << latitude_to_meters
            << "\n---------------------------------------------------------\n";
}

void OptionalConfigParams::AddSupersToDomainParams::set_params(const YAML::Node& config) {
  const YAML::Node node = config["boundary_conditions"];

  if (config["initsupers"] && config["initsupers"]["initnsupers"]) {
    initnsupers = config["initsupers"]["initnsupers"].as<size_t>();
  } else {
    initnsupers = config["domain"]["maxnsupers"].as<size_t>();
  }
  newnsupers = node["newnsupers"].as<size_t>();
  LOWER_COORD3LIM = node["LOWER_COORD3LIM"].as<double>();
  UPPER_COORD3LIM = node["UPPER_COORD3LIM"].as<double>();
  DRYRADIUS = node["DRYRADIUS"].as<double>();
  MINRADIUS = node["MINRADIUS"].as<double>();
  MAXRADIUS = node["MAXRADIUS"].as<double>();
  NUMCONC_a = node["NUMCONC_a"].as<double>();
  GEOMEAN_a = node["GEOMEAN_a"].as<double>();
  geosigma_a = node["geosigma_a"].as<double>();
  NUMCONC_b = node["NUMCONC_b"].as<double>();
  GEOMEAN_b = node["GEOMEAN_b"].as<double>();
  geosigma_b = node["geosigma_b"].as<double>();
}

void OptionalConfigParams::AddSupersToDomainParams::print_params() const {
  std::cout << "\n-------- AddSupersToDomain Configuration Parameters --------------"
            << "\ninitnsupers: " << initnsupers << "\nnewnsupers: " << newnsupers
            << "\nLOWER_COORD3LIM: " << LOWER_COORD3LIM << "\nUPPER_COORD3LIM: " << UPPER_COORD3LIM
            << "\nDRYRADIUS: " << DRYRADIUS << "\nMINRADIUS: " << MINRADIUS
            << "\nMAXRADIUS: " << MAXRADIUS << "\nNUMCONC_a: " << NUMCONC_a
            << "\nGEOMEAN_a: " << GEOMEAN_a << "\ngeosigma_a: " << geosigma_a
            << "\nNUMCONC_b: " << NUMCONC_b << "\nGEOMEAN_b: " << GEOMEAN_b
            << "\ngeosigma_b: " << geosigma_b
            << "\n---------------------------------------------------------\n";
}

void OptionalConfigParams::PythonBindingsParams::set_params(const YAML::Node& config) {
  const YAML::Node node = config["python_bindings"];
  const YAML::Node mphys_node = config["microphysics"];

  if (node["enable_terminal_velocity"]) {
    enable_terminal_velocity = node["enable_terminal_velocity"].as<bool>();
  }

  if (node["enable_condensation"]) {
    enable_condensation = node["enable_condensation"].as<bool>();

    if (enable_condensation && !mphys_node) {
      throw std::invalid_argument("condensation enabled but condensation parameters not set");
    } else if (enable_condensation && !mphys_node["condensation"]) {
      throw std::invalid_argument("condensation enabled but condensation parameters not set");
    } else if (!(enable_condensation) && mphys_node) {
      if (mphys_node["condensation"]) {
        throw std::invalid_argument("condensation parameters set but condensation not enabled");
      }
    }
  }

  if (node["enable_collisions"]) {
    enable_collisions = node["enable_collisions"].as<bool>();
  }

  if (node["collision_kernel"]) {
    collision_kernel = node["collision_kernel"].as<std::string>();
    if (collision_kernel != "simmel2002" && collision_kernel != "long1974" &&
        collision_kernel != "consteffhydro" && collision_kernel != "berry1967") {
      throw std::invalid_argument(
          "collision_kernel '" + collision_kernel +
          "' not recognised, please choose from: simmel2002, long1974, consteffhydro, berry1967");
    }
  }

  if (node["enable_observers"]) {
    const YAML::Node obs_node = node["enable_observers"];
    if (obs_node["time"]) {
      enable_observers.time = obs_node["time"].as<bool>();
    }
    if (obs_node["gbxindex"]) {
      enable_observers.gbxindex = obs_node["gbxindex"].as<bool>();
    }
    if (obs_node["totnsupers"]) {
      enable_observers.totnsupers = obs_node["totnsupers"].as<bool>();
    }
    if (obs_node["massmoms"]) {
      enable_observers.massmoms = obs_node["massmoms"].as<bool>();
    }
    if (obs_node["rainmassmoms"]) {
      enable_observers.rainmassmoms = obs_node["rainmassmoms"].as<bool>();
    }
    if (obs_node["gridboxes"]) {
      enable_observers.gridboxes = obs_node["gridboxes"].as<bool>();
    }
    if (obs_node["superdrops"]) {
      enable_observers.superdrops = obs_node["superdrops"].as<bool>();
    }
    if (obs_node["precip"]) {
      enable_observers.precip = obs_node["precip"].as<bool>();
    }
  }
}

void OptionalConfigParams::PythonBindingsParams::print_params() const {
  std::cout << "\n-------- Python Bindings Configuration Parameters --------------"
            << "\nenable_terminal_velocity: " << enable_terminal_velocity
            << "\nenable_condensation: " << enable_condensation
            << "\nenable_collisions: " << enable_collisions
            << "\ncollision_kernel: " << collision_kernel
            << "\nenable_observers.time: " << enable_observers.time
            << "\nenable_observers.gbxindex: " << enable_observers.gbxindex
            << "\nenable_observers.totnsupers: " << enable_observers.totnsupers
            << "\nenable_observers.massmoms: " << enable_observers.massmoms
            << "\nenable_observers.rainmassmoms: " << enable_observers.rainmassmoms
            << "\nenable_observers.gridboxes: " << enable_observers.gridboxes
            << "\nenable_observers.superdrops: " << enable_observers.superdrops
            << "\nenable_observers.precip: " << enable_observers.precip
            << "\n---------------------------------------------------------\n";
}
