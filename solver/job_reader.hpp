// SPDX-License-Identifier: MIT
#pragma once

#include "linear_elastic.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <istream>
#include <iterator>
#include <limits>
#include <map>
#include <nlohmann/json.hpp>
#include <numeric>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace job_reader {
using nlohmann::json;

enum class ElementType { tet4, tet10, hex8, hex27, wedge6, pyramid5, mixed };

struct Element {
  json nodes;
  json region;
  ElementType type = ElementType::tet4;
};

struct ContactFacet {
  std::size_t element;
  int face;
  std::vector<std::size_t> nodes;
};

struct ContactSurface {
  std::string id;
  std::vector<ContactFacet> facets;
};

struct SurfacePair {
  struct Coulomb {
    double coefficient, tangential_stiffness_MPa_per_mm;
  };
  std::string id;
  std::size_t slave, master; // Indices into SurfaceContact::surfaces.
  double penalty_N_per_mm3, search_distance_mm;
  bool self_contact = false;
  double initial_gap_offset_mm = 0;
  std::optional<Coulomb> friction = std::nullopt;
};

struct SurfaceContact {
  std::vector<ContactSurface> surfaces;
  std::vector<SurfacePair> pairs;
};

struct Job {
  ElementType element_type;
  json input;
  std::vector<Element> elements;
  json boundary_faces;
  std::map<int, linear_elastic::Material> region_materials;
  std::optional<SurfaceContact> surface_contact = std::nullopt;
};

inline bool nonlinear_neo_hookean(const Job &job) {
  return job.input.value("analysis", json()) == "nonlinear_neo_hookean";
}

inline Job adapt_v1(json input) {
  Job job{ElementType::tet4, std::move(input), {}, json::array(), {}};
  const auto &elements = job.input.at("elements");
  if (!elements.is_array())
    throw std::runtime_error("elements must be an array");
  job.elements.reserve(elements.size());
  for (const auto &nodes : elements)
    job.elements.push_back({nodes, 1});
  return job;
}

inline bool is_nonnegative_integer(const json &value) {
  return value.is_number_unsigned() || (value.is_number_integer() && value.get<std::int64_t>() >= 0);
}

inline bool is_region_id(const json &value) {
  return is_nonnegative_integer(value) && value != 0 &&
         value.get<std::uint64_t>() <= std::numeric_limits<int>::max();
}

inline std::size_t node_reference(const json &value, std::size_t node_count,
                                  const std::string &location) {
  if (!is_nonnegative_integer(value) || value.get<std::uint64_t>() >= node_count)
    throw std::runtime_error(location + ": node index must be a zero-based integer in range; got " +
                             value.dump());
  return value.get<std::size_t>();
}

template <std::size_t N>
std::array<std::size_t, N> connectivity(const json &nodes, std::size_t node_count,
                                        const std::string &location) {
  if (!nodes.is_array() || nodes.size() != N)
    throw std::runtime_error(location + ": expected " + std::to_string(N) + " node indices");
  std::array<std::size_t, N> ids;
  for (std::size_t i = 0; i < N; ++i)
    ids[i] = node_reference(nodes[i], node_count, location);
  auto sorted = ids;
  std::sort(sorted.begin(), sorted.end());
  if (std::adjacent_find(sorted.begin(), sorted.end()) != sorted.end())
    throw std::runtime_error(location + ": duplicate local node index");
  return ids;
}

using Tri6 = std::array<std::size_t, 6>;

// MFEM Tet faces with outward corner order, followed by the Tet10 midsides in Tri6 order.
inline constexpr std::size_t tet_face_slots[4][6] = {
    {1, 2, 3, 7, 9, 8}, {0, 3, 2, 6, 9, 5}, {0, 1, 3, 4, 8, 6}, {0, 2, 1, 5, 7, 4}};

inline std::array<std::size_t, 3> face_corners(const Tri6 &face) {
  std::array<std::size_t, 3> corners{face[0], face[1], face[2]};
  std::sort(corners.begin(), corners.end());
  return corners;
}

inline Tri6 rotate_face_to_first_corner(Tri6 face) {
  const auto start = std::min_element(face.begin(), face.begin() + 3) - face.begin();
  std::rotate(face.begin(), face.begin() + start, face.begin() + 3);
  std::rotate(face.begin() + 3, face.begin() + 3 + start, face.end());
  return face;
}

inline void validate_nodal_references(const Job &job, std::size_t node_count) {
  for (const std::string field : {"dirichlet", "loads"}) {
    if (!job.input.contains(field))
      continue;
    const auto &entries = job.input.at(field);
    if (!entries.is_array())
      throw std::runtime_error(field + " must be an array");
    for (std::size_t i = 0; i < entries.size(); ++i) {
      const auto location = field + "[" + std::to_string(i) + "].node";
      if (!entries[i].contains("node"))
        throw std::runtime_error(location + ": missing node reference");
      node_reference(entries[i].at("node"), node_count, location);
    }
  }
}

inline void validate_non_tet10(const Job &job) {
  const auto &nodes = job.input.at("nodes");
  if (!nodes.is_array())
    throw std::runtime_error("nodes must be an array");
  for (std::size_t i = 0; i < job.elements.size(); ++i) {
    const auto &element = job.elements[i];
    const auto location = "elements[" + std::to_string(i) + "]";
    const auto path = location + ".nodes";
    if (element.type == ElementType::pyramid5)
      connectivity<5>(element.nodes, nodes.size(), path);
    else if (element.type == ElementType::wedge6)
      connectivity<6>(element.nodes, nodes.size(), path);
    else if (element.type == ElementType::hex8)
      connectivity<8>(element.nodes, nodes.size(), path);
    else
      connectivity<27>(element.nodes, nodes.size(), path);
    if (!is_region_id(element.region))
      throw std::runtime_error(location + ".region: expected a positive integer in MFEM's int range");
  }
  validate_nodal_references(job, nodes.size());
}

inline void validate_tet10(const Job &job) {
  const auto &nodes = job.input.at("nodes");
  if (!nodes.is_array())
    throw std::runtime_error("nodes must be an array");
  if (job.elements.empty())
    throw std::runtime_error("elements must contain at least one Tet10");

  struct FaceOwner {
    Tri6 face;
    bool shared = false;
  };
  std::map<std::array<std::size_t, 3>, FaceOwner> owners;
  for (std::size_t i = 0; i < job.elements.size(); ++i) {
    const auto &element = job.elements[i];
    const auto location = "elements[" + std::to_string(i) + "]";
    const auto tet = connectivity<10>(element.nodes, nodes.size(), location + ".nodes");
    if (!is_region_id(element.region))
      throw std::runtime_error(location + ".region: expected a positive integer in MFEM's int range");
    if (job.boundary_faces.empty())
      continue;
    for (const auto &slots : tet_face_slots) {
      const Tri6 face{tet[slots[0]], tet[slots[1]], tet[slots[2]],
                     tet[slots[3]], tet[slots[4]], tet[slots[5]]};
      auto [owner, inserted] = owners.try_emplace(face_corners(face), FaceOwner{face});
      if (!inserted)
        owner->second.shared = true;
    }
  }

  for (std::size_t i = 0; i < job.boundary_faces.size(); ++i) {
    const auto &entry = job.boundary_faces[i];
    const auto location = "boundary_faces[" + std::to_string(i) + "]";
    if (!entry.at("tag").is_number_integer())
      throw std::runtime_error(location + ".tag: expected an integer");
    const auto face = connectivity<6>(entry.at("nodes"), nodes.size(), location + ".nodes");
    const auto owner = owners.find(face_corners(face));
    const auto tag = location + " (tag " + entry.at("tag").dump() + ")";
    if (owner == owners.end())
      throw std::runtime_error(tag + ": orphan face tag has no Tet10 owner");
    if (owner->second.shared)
      throw std::runtime_error(tag + ": face must have exactly one Tet10 owner");
    if (rotate_face_to_first_corner(face) != rotate_face_to_first_corner(owner->second.face))
      throw std::runtime_error(tag + ": nodes must match the owner's outward Tri6 order");
  }

  validate_nodal_references(job, nodes.size());
}

inline linear_elastic::Vector material_vector(const json &value, const std::string &field) {
  if (!value.is_array() || value.size() != 3)
    throw std::runtime_error(field + " must have three entries");
  linear_elastic::Vector vector;
  for (int i = 0; i < 3; ++i) {
    if (!value[i].is_number() || !std::isfinite(value[i].get<double>()))
      throw std::runtime_error(field + " must contain finite numbers");
    vector[i] = value[i].get<double>();
  }
  return vector;
}

inline linear_elastic::Material read_linear_material(const json &entry, const std::string &location,
                                                     bool nonlinear = false) {
  if (!entry.is_object())
    throw std::runtime_error(location + ": expected a material object");
  std::optional<double> density;
  if (entry.contains("density_kg_per_m3")) {
    const auto &value = entry.at("density_kg_per_m3");
    if (!value.is_number())
      throw std::runtime_error(location + ".density_kg_per_m3: expected a number");
    density = value.get<double>();
  }
  try {
    const std::string expected = nonlinear ? "neo_hookean" : "isotropic";
    const auto model = entry.value("model", expected);
    if (!nonlinear && model == "orthotropic") {
      linear_elastic::Axes axes = {{{1,0,0}, {0,1,0}, {0,0,1}}};
      if (entry.contains("axes")) {
        const auto &values = entry.at("axes");
        if (!values.is_array() || values.size() != 3)
          throw std::runtime_error("axes must contain three material direction vectors");
        for (int i = 0; i < 3; ++i)
          axes[i] = material_vector(values[i], "axes");
      }
      const auto young = material_vector(entry.value("young_moduli", json()), "young_moduli");
      const auto poisson = material_vector(entry.value("poisson_ratios", json()), "poisson_ratios");
      const auto shear = material_vector(entry.value("shear_moduli", json()), "shear_moduli");
      return {linear_elastic::orthotropic_stiffness(young, poisson, shear, axes), density};
    }
    if (model != expected)
      throw std::runtime_error(nonlinear ? "nonlinear_neo_hookean requires neo_hookean materials"
                                         : "unknown linear material model: " + model);
    if (!entry.contains("young_modulus") || !entry.at("young_modulus").is_number() ||
        !entry.contains("poisson_ratio") || !entry.at("poisson_ratio").is_number())
      throw std::runtime_error("expected numeric young_modulus and poisson_ratio");
    return linear_isotropic::Material(entry.at("young_modulus").get<double>(),
                                      entry.at("poisson_ratio").get<double>(), density);
  } catch (const std::runtime_error &error) {
    throw std::runtime_error(location + ": " + error.what());
  }
}

inline void read_region_materials(Job &job) {
  const bool nonlinear = nonlinear_neo_hookean(job);
  const bool homogeneous = job.input.contains("material");
  if (homogeneous == job.input.contains("region_materials"))
    throw std::runtime_error("schema_version 2 requires exactly one of material or region_materials");

  if (homogeneous) {
    const auto material = read_linear_material(job.input.at("material"), "material", nonlinear);
    for (const auto &element : job.elements)
      job.region_materials.try_emplace(element.region.get<int>(), material);
    return;
  }

  const auto &entries = job.input.at("region_materials");
  if (!entries.is_array())
    throw std::runtime_error("region_materials must be an array");
  for (std::size_t i = 0; i < entries.size(); ++i) {
    const auto &entry = entries[i];
    const auto location = "region_materials[" + std::to_string(i) + "]";
    if (!entry.contains("region") || !is_region_id(entry.at("region")))
      throw std::runtime_error(location + ".region: expected a positive integer in MFEM's int range");
    const int region = entry.at("region").get<int>();
    if (!job.region_materials.try_emplace(region, read_linear_material(entry, location, nonlinear)).second)
      throw std::runtime_error(location + ": duplicate material for region " + std::to_string(region));
  }
  for (std::size_t i = 0; i < job.elements.size(); ++i) {
    const int region = job.elements[i].region.get<int>();
    if (job.region_materials.find(region) == job.region_materials.end())
      throw std::runtime_error("elements[" + std::to_string(i) + "]: no material for region " +
                               std::to_string(region));
  }
}

inline ElementType v2_element_type(const json &type) {
  if (type == "tet10")
    return ElementType::tet10;
  if (type == "hex8")
    return ElementType::hex8;
  if (type == "hex27")
    return ElementType::hex27;
  if (type == "wedge6")
    return ElementType::wedge6;
  if (type == "pyramid5")
    return ElementType::pyramid5;
  throw std::runtime_error("schema_version 2 expects tet10, hex8, hex27, wedge6 or pyramid5 elements");
}

inline bool is_linear_hybrid(ElementType type) {
  return type == ElementType::hex8 || type == ElementType::wedge6 ||
         type == ElementType::pyramid5 || type == ElementType::mixed;
}

inline bool requires_assembled_cpu(ElementType type) {
  return type == ElementType::wedge6 || type == ElementType::pyramid5 || type == ElementType::mixed;
}

inline constexpr const char *cpu_only_hybrid_message =
    "Wedge6, Pyramid5 and mixed linear solid jobs require the assembled CPU backend";

inline const char *element_family_name(ElementType type) {
  switch (type) {
  case ElementType::tet4:
    return "Tet4";
  case ElementType::tet10:
    return "Tet10";
  case ElementType::hex8:
    return "Hex8";
  case ElementType::hex27:
    return "Hex27";
  case ElementType::wedge6:
    return "Wedge6";
  case ElementType::pyramid5:
    return "Pyramid5";
  case ElementType::mixed:
    return "Mixed linear solid";
  }
  throw std::runtime_error("unknown element family");
}

inline Job read_v2(json input) {
  Job job{ElementType::tet10, std::move(input), {}, json::array(), {}};
  const auto &elements = job.input.at("elements");
  if (!elements.is_array())
    throw std::runtime_error("elements must be an array");
  if (!elements.empty())
    job.element_type = v2_element_type(elements.front().at("type"));
  job.elements.reserve(elements.size());
  for (const auto &element : elements) {
    const auto type = v2_element_type(element.at("type"));
    if (type != job.element_type) {
      if (!is_linear_hybrid(type) || !is_linear_hybrid(job.element_type))
        throw std::runtime_error("schema_version 2 requires all elements to be tet10 or all hex8 or "
                                 "all hex27, or a combination of hex8, wedge6 and pyramid5");
      job.element_type = ElementType::mixed;
    }
    job.elements.push_back({element.at("nodes"), element.at("region"), type});
  }
  if (job.element_type != ElementType::tet10) {
    if (nonlinear_neo_hookean(job))
      throw std::runtime_error("nonlinear_neo_hookean requires schema_version 2 Tet10 elements");
    const std::string family = element_family_name(job.element_type);
    for (const char *field : {"contact", "surface_loads", "body_acceleration_mm_per_s2"})
      if (job.input.contains(field))
        throw std::runtime_error(family + " does not support " + field);
    if (job.input.contains("boundary_faces")) {
      const auto &faces = job.input.at("boundary_faces");
      if (!faces.is_array() || !faces.empty())
        throw std::runtime_error(family + " requires boundary_faces to be omitted or an empty array");
    }
    validate_non_tet10(job);
    read_region_materials(job);
    return job;
  }
  if (job.input.contains("boundary_faces")) {
    const auto &faces = job.input.at("boundary_faces");
    if (!faces.is_array())
      throw std::runtime_error("boundary_faces must be an array");
    for (const auto &face : faces) {
      if (face.at("type") != "tri6")
        throw std::runtime_error("schema_version 2 expects tri6 boundary faces");
      job.boundary_faces.push_back({{"nodes", face.at("nodes")}, {"tag", face.at("tag")}});
    }
  }
  validate_tet10(job);
  read_region_materials(job);
  return job;
}

inline std::optional<SurfaceContact> read_surface_contact(const Job &job) {
  const auto contact = job.input.find("contact");
  if (contact == job.input.end() || !contact->is_object() ||
      contact->value("type", json()) != "surface_pairs")
    return std::nullopt;

  const auto field = [](const json &object, const char *key, const std::string &path) -> const json & {
    if (!object.contains(key))
      throw std::runtime_error(path + "." + key + ": missing required field");
    return object.at(key);
  };
  const auto id = [&](const json &entry, const char *key, const std::string &path) {
    const auto &value = field(entry, key, path);
    if (!value.is_string() || value.get_ref<const std::string &>().empty())
      throw std::runtime_error(path + "." + key + ": expected a nonempty string");
    return value.get<std::string>();
  };
  const auto list = [&](const json &entry, const char *key, const std::string &path) -> const json & {
    const auto &value = field(entry, key, path);
    if (!value.is_array() || value.empty())
      throw std::runtime_error(path + "." + key + ": expected a nonempty array");
    return value;
  };
  const auto index = [&](const json &entry, const char *key, std::size_t limit,
                         const std::string &path) -> std::size_t {
    const auto &value = field(entry, key, path);
    if (!is_nonnegative_integer(value) || value.get<std::uint64_t>() >= limit)
      throw std::runtime_error(path + "." + key + ": expected a zero-based index in range");
    return value.get<std::size_t>();
  };

  const auto &mesh_nodes = job.input.at("nodes");
  if (!mesh_nodes.is_array())
    throw std::runtime_error("nodes must be an array for surface_pairs contact");
  if (job.element_type != ElementType::tet4 && job.element_type != ElementType::tet10)
    throw std::runtime_error("surface_pairs contact requires Tet4 or Tet10 elements");
  const int facet_size = job.element_type == ElementType::tet4 ? 3 : 6;
  if (facet_size == 3)
    for (std::size_t e = 0; e < job.elements.size(); ++e)
      connectivity<4>(job.elements[e].nodes, mesh_nodes.size(), "elements[" + std::to_string(e) + "]");
  using FaceKey = std::array<std::size_t, 3>;
  const auto face_key = [](const json &nodes, int face) {
    const auto &slots = tet_face_slots[face];
    FaceKey key{nodes[slots[0]].get<std::size_t>(), nodes[slots[1]].get<std::size_t>(),
                nodes[slots[2]].get<std::size_t>()};
    std::sort(key.begin(), key.end());
    return key;
  };
  SurfaceContact result;
  std::map<std::string, std::size_t> surface_ids;
  std::map<FaceKey, std::pair<int, std::string>> owners;
  for (const auto &entry : list(*contact, "surfaces", "contact")) {
    const auto path = "contact.surfaces[" + std::to_string(result.surfaces.size()) + "]";
    auto surface_id = id(entry, "id", path);
    if (!surface_ids.emplace(surface_id, result.surfaces.size()).second)
      throw std::runtime_error(path + ".id: duplicate surface ID " + surface_id);
    ContactSurface surface{std::move(surface_id), {}};
    std::set<std::pair<std::size_t, int>> seen;
    for (const auto &entry_face : list(entry, "faces", path)) {
      const auto face_path = path + ".faces[" + std::to_string(surface.facets.size()) + "]";
      const auto element = index(entry_face, "element", job.elements.size(), face_path);
      const auto face = static_cast<int>(index(entry_face, "face", 4, face_path));
      if (!seen.emplace(element, face).second)
        throw std::runtime_error(face_path + ": duplicate face in surface");
      const auto &nodes = job.elements[element].nodes;
      ContactFacet facet{element, face, {}};
      for (int a = 0; a < facet_size; ++a)
        facet.nodes.push_back(nodes[tet_face_slots[face][a]].get<std::size_t>());
      owners.try_emplace(face_key(nodes, face), 0, face_path);
      surface.facets.push_back(std::move(facet));
    }
    result.surfaces.push_back(std::move(surface));
  }
  for (const auto &element : job.elements) {
    const auto &nodes = element.nodes;
    for (int face = 0; face < 4; ++face)
      if (auto owner = owners.find(face_key(nodes, face)); owner != owners.end())
        ++owner->second.first;
  }
  for (const auto &[key, owner] : owners)
    if (owner.first != 1)
      throw std::runtime_error(owner.second + ": contact face must have exactly one owner");

  using PairKey = std::pair<std::size_t, std::size_t>;
  const auto pair_key = [](std::size_t a, std::size_t b) -> PairKey {
    return {std::min(a, b), std::max(a, b)};
  };
  const auto surface = [&](const json &name, const std::string &path) {
    if (!name.is_string() || name.get_ref<const std::string &>().empty())
      throw std::runtime_error(path + ": expected a nonempty string");
    const auto &value = name.get_ref<const std::string &>();
    const auto match = surface_ids.find(value);
    if (match == surface_ids.end())
      throw std::runtime_error(path + ": unknown surface ID " + value);
    return match->second;
  };
  const auto control = [&](const json &entry, const char *key, const std::string &path, bool allow_zero) {
    const auto &value = field(entry, key, path);
    const double number = value.is_number() ? value.get<double>() : -1.0;
    if (!std::isfinite(number) || number < 0.0 || (!allow_zero && number == 0.0))
      throw std::runtime_error(path + "." + key + ": expected a finite " +
                               (allow_zero ? "nonnegative" : "positive") + " number");
    return number;
  };
  const auto gap_offset = [](const json &entry, const std::string &path) {
    const auto value = entry.find("initial_gap_offset_mm");
    if (value == entry.end())
      return 0.0;
    if (!value->is_number() || !std::isfinite(value->get<double>()))
      throw std::runtime_error(path + ".initial_gap_offset_mm: expected a finite number");
    return value->get<double>();
  };

  std::set<PairKey> excluded;
  if (const auto entries = contact->find("pair_exclusions"); entries != contact->end()) {
    if (!entries->is_array())
      throw std::runtime_error("contact.pair_exclusions: expected an array");
    for (std::size_t i = 0; i < entries->size(); ++i) {
      const auto path = "contact.pair_exclusions[" + std::to_string(i) + "]";
      const auto &entry = (*entries)[i];
      if (!entry.is_array() || entry.size() != 2)
        throw std::runtime_error(path + ": expected two surface IDs");
      const auto a = surface(entry[0], path + "[0]"), b = surface(entry[1], path + "[1]");
      if (a == b)
        throw std::runtime_error(path + ": expected two different surfaces");
      excluded.insert(pair_key(a, b));
    }
  }

  const auto automatic = contact->find("automatic_pairing");
  const json empty = json::array();
  const json *manual = &empty;
  if (automatic == contact->end()) {
    manual = &list(*contact, "pairs", "contact");
  } else if (const auto pairs = contact->find("pairs"); pairs != contact->end()) {
    if (!pairs->is_array())
      throw std::runtime_error("contact.pairs: expected an array");
    manual = &*pairs;
  }
  std::set<std::string> pair_ids;
  std::set<PairKey> explicit_pairs;
  for (const auto &entry : *manual) {
    const auto path = "contact.pairs[" + std::to_string(result.pairs.size()) + "]";
    auto pair_id = id(entry, "id", path);
    if (!pair_ids.insert(pair_id).second)
      throw std::runtime_error(path + ".id: duplicate pair ID " + pair_id);
    const auto slave = surface(field(entry, "slave", path), path + ".slave");
    const auto master = surface(field(entry, "master", path), path + ".master");
    const auto mode = entry.find("self_contact");
    if (mode != entry.end() && !mode->is_boolean())
      throw std::runtime_error(path + ".self_contact: expected a boolean");
    const bool self_contact = mode != entry.end() && mode->get<bool>();
    if (self_contact && slave != master)
      throw std::runtime_error(path + ": self_contact requires the same surface in both roles");
    if (!self_contact && slave == master)
      throw std::runtime_error(path + ": slave and master must reference different surfaces unless self_contact is true");
    const auto key = pair_key(slave, master);
    if (excluded.count(key))
      throw std::runtime_error(path + ": explicit pair conflicts with contact.pair_exclusions");
    if (!explicit_pairs.insert(key).second && self_contact)
      throw std::runtime_error(path + ": duplicate self_contact surface");
    std::optional<SurfacePair::Coulomb> friction;
    if (const auto value = entry.find("friction"); value != entry.end()) {
      const auto friction_path = path + ".friction";
      if (job.element_type != ElementType::tet4 && !nonlinear_neo_hookean(job))
        throw std::runtime_error(friction_path + ": expected a Coulomb control object on Tet4");
      if (!value->is_object())
        throw std::runtime_error(friction_path + (job.element_type == ElementType::tet4
                                   ? ": expected a Coulomb control object on Tet4"
                                   : ": expected a Coulomb control object"));
      friction = SurfacePair::Coulomb{control(*value, "coefficient", friction_path, true),
                                       control(*value, "tangential_stiffness_MPa_per_mm", friction_path, false)};
    }
    result.pairs.push_back({std::move(pair_id), slave, master,
                            control(entry, "penalty_N_per_mm3", path, false),
                            control(entry, "search_distance_mm", path, true), self_contact,
                            gap_offset(entry, path), friction});
  }
  if (automatic == contact->end())
    return result;

  constexpr auto path = "contact.automatic_pairing";
  if (!automatic->is_object())
    throw std::runtime_error(std::string(path) + ": expected an object");
  if (automatic->contains("friction"))
    throw std::runtime_error(std::string(path) + ".friction: Coulomb controls require an explicit pair");
  const auto penalty = control(*automatic, "penalty_N_per_mm3", path, false);
  const auto padding = control(*automatic, "search_distance_mm", path, true);
  const auto offset = gap_offset(*automatic, path);
  // Shared volume nodes define connected bodies. This is topology only.
  // The existing broad phase discovers which eligible interfaces are close
  // using the caller's current coordinates, including after motion.
  std::vector<std::size_t> parent(mesh_nodes.size());
  std::iota(parent.begin(), parent.end(), 0);
  const auto root = [&](std::size_t n) {
    while (n != parent[n]) {
      parent[n] = parent[parent[n]];
      n = parent[n];
    }
    return n;
  };
  for (const auto &element : job.elements) {
    const auto first = root(element.nodes[0].get<std::size_t>());
    for (const auto &node : element.nodes)
      parent[root(node.get<std::size_t>())] = first;
  }
  std::vector<std::size_t> body;
  for (const auto &set : result.surfaces) {
    const auto first = root(set.facets.front().nodes.front());
    for (const auto &facet : set.facets)
      if (root(facet.nodes.front()) != first)
        throw std::runtime_error(std::string(path) + ": surface " + set.id + " spans multiple bodies");
    body.push_back(first);
  }
  for (auto a = surface_ids.begin(); a != surface_ids.end(); ++a) {
    for (auto b = std::next(a); b != surface_ids.end(); ++b) {
      const auto slave = a->second, master = b->second;
      const auto key = pair_key(slave, master);
      if (body[slave] == body[master] || excluded.count(key) || explicit_pairs.count(key))
        continue;
      const auto pair_id = "auto:" + json::array({a->first, b->first}).dump();
      if (!pair_ids.insert(pair_id).second)
        throw std::runtime_error(std::string(path) + ": generated pair ID conflicts with explicit pair " + pair_id);
      result.pairs.push_back({pair_id, slave, master, penalty, padding, false, offset});
    }
  }
  return result;
}

inline Job read(json input) {
  const auto &version = input.at("schema_version");
  if (version != 1 && version != 2)
    throw std::runtime_error("Unsupported schema_version");
  if (input.at("units") != "mm_N_MPa")
    throw std::runtime_error("Units must be mm_N_MPa");
  auto job = version == 1 ? adapt_v1(std::move(input)) : read_v2(std::move(input));
  if (nonlinear_neo_hookean(job)) {
    if (job.element_type != ElementType::tet10)
      throw std::runtime_error("nonlinear_neo_hookean requires schema_version 2 Tet10 elements");
    for (const char *field : {"surface_loads", "body_acceleration_mm_per_s2"})
      if (job.input.contains(field))
        throw std::runtime_error(std::string("nonlinear_neo_hookean does not support ") + field);
    if (const auto entry = job.input.find("contact"); entry != job.input.end())
      if (!entry->is_object() || entry->value("type", json()) != "surface_pairs" ||
          entry->contains("automatic_pairing"))
        throw std::runtime_error("nonlinear_neo_hookean does not support contact outside explicit surface_pairs");
  }
  job.surface_contact = read_surface_contact(job);
  if (nonlinear_neo_hookean(job) && job.surface_contact) {
    const auto &contact = *job.surface_contact;
    if (contact.pairs.size() != 1 || contact.pairs[0].self_contact ||
        contact.surfaces[contact.pairs[0].slave].facets.size() != 1 ||
        contact.surfaces[contact.pairs[0].master].facets.size() != 1)
      throw std::runtime_error("nonlinear_neo_hookean contact requires one explicit pair of single Tri6 faces");
    const auto &pair = contact.pairs[0];
    const auto &slave = contact.surfaces[pair.slave].facets[0].nodes;
    const auto &master = contact.surfaces[pair.master].facets[0].nodes;
    for (const auto node : slave)
      if (std::find(master.begin(), master.end(), node) != master.end())
        throw std::runtime_error("nonlinear_neo_hookean contact faces must have disjoint nodes");
  }
  return job;
}

inline Job read(std::istream &source) {
  json input;
  source >> input;
  return read(std::move(input));
}
} // namespace job_reader
