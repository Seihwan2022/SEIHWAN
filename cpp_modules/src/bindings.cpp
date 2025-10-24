#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/operators.h>
#include "../include/molecule.h"

namespace py = pybind11;
using namespace molviewer;

PYBIND11_MODULE(molviewer_cpp, m) {
    m.doc() = "High-performance molecular viewer C++ module";

    // Vec3 class
    py::class_<Vec3>(m, "Vec3")
        .def(py::init<>())
        .def(py::init<double, double, double>())
        .def_readwrite("x", &Vec3::x)
        .def_readwrite("y", &Vec3::y)
        .def_readwrite("z", &Vec3::z)
        .def("__add__", &Vec3::operator+)
        .def("__sub__", &Vec3::operator-)
        .def("__mul__", &Vec3::operator*)
        .def("__truediv__", &Vec3::operator/)
        .def("dot", &Vec3::dot)
        .def("cross", &Vec3::cross)
        .def("length", &Vec3::length)
        .def("normalize", &Vec3::normalize)
        .def("distance", &Vec3::distance)
        .def("__repr__", [](const Vec3& v) {
            return "Vec3(" + std::to_string(v.x) + ", " +
                   std::to_string(v.y) + ", " +
                   std::to_string(v.z) + ")";
        });

    // Atom class
    py::class_<Atom>(m, "Atom")
        .def(py::init<>())
        .def_readwrite("serial", &Atom::serial)
        .def_readwrite("name", &Atom::name)
        .def_readwrite("element", &Atom::element)
        .def_readwrite("resname", &Atom::resname)
        .def_readwrite("chain", &Atom::chain)
        .def_readwrite("resnum", &Atom::resnum)
        .def_readwrite("coord", &Atom::coord)
        .def_readwrite("occupancy", &Atom::occupancy)
        .def_readwrite("tempFactor", &Atom::tempFactor)
        .def_readwrite("is_hetatm", &Atom::is_hetatm)
        .def("__repr__", [](const Atom& a) {
            return "Atom(" + a.name + ", " + a.element + ", " +
                   std::to_string(a.coord.x) + ", " +
                   std::to_string(a.coord.y) + ", " +
                   std::to_string(a.coord.z) + ")";
        });

    // Bond class
    py::class_<Bond>(m, "Bond")
        .def(py::init<int, int, int>())
        .def_readwrite("atom1_idx", &Bond::atom1_idx)
        .def_readwrite("atom2_idx", &Bond::atom2_idx)
        .def_readwrite("order", &Bond::order);

    // SSType enum
    py::enum_<SSType>(m, "SSType")
        .value("COIL", SSType::COIL)
        .value("HELIX", SSType::HELIX)
        .value("SHEET", SSType::SHEET)
        .value("TURN", SSType::TURN)
        .export_values();

    // SecondaryStructure class
    py::class_<SecondaryStructure>(m, "SecondaryStructure")
        .def(py::init<>())
        .def_readwrite("type", &SecondaryStructure::type)
        .def_readwrite("chain", &SecondaryStructure::chain)
        .def_readwrite("start_resnum", &SecondaryStructure::start_resnum)
        .def_readwrite("end_resnum", &SecondaryStructure::end_resnum);

    // Molecule class
    py::class_<Molecule>(m, "Molecule")
        .def(py::init<>())
        .def("add_atom", &Molecule::addAtom)
        .def("add_bond", &Molecule::addBond)
        .def("add_secondary_structure", &Molecule::addSecondaryStructure)
        .def("get_atoms", &Molecule::getAtoms, py::return_value_policy::reference_internal)
        .def("get_bonds", &Molecule::getBonds, py::return_value_policy::reference_internal)
        .def("get_secondary_structures", &Molecule::getSecondaryStructures,
             py::return_value_policy::reference_internal)
        .def("get_atom_count", &Molecule::getAtomCount)
        .def("get_bond_count", &Molecule::getBondCount)
        .def("get_center_of_mass", &Molecule::getCenterOfMass)
        .def("get_bounding_box", [](const Molecule& mol) {
            Vec3 min_coord, max_coord;
            mol.getBoundingBox(min_coord, max_coord);
            return py::make_tuple(min_coord, max_coord);
        })
        .def("find_atoms_in_radius", &Molecule::findAtomsInRadius)
        .def("detect_bonds", &Molecule::detectBonds, py::arg("max_bond_length") = 1.8)
        .def("calculate_secondary_structure", &Molecule::calculateSecondaryStructure)
        .def_static("calculate_rmsd", &Molecule::calculateRMSD);

    // PDBParser class
    py::class_<PDBParser>(m, "PDBParser")
        .def_static("parse", &PDBParser::parse)
        .def_static("parse_file", &PDBParser::parseFile);

    // SurfaceCalculator classes
    py::class_<SurfaceCalculator::SurfacePoint>(m, "SurfacePoint")
        .def_readwrite("position", &SurfaceCalculator::SurfacePoint::position)
        .def_readwrite("normal", &SurfaceCalculator::SurfacePoint::normal)
        .def_readwrite("atom_idx", &SurfaceCalculator::SurfacePoint::atom_idx);

    py::class_<SurfaceCalculator::Triangle>(m, "Triangle")
        .def_readwrite("v1", &SurfaceCalculator::Triangle::v1)
        .def_readwrite("v2", &SurfaceCalculator::Triangle::v2)
        .def_readwrite("v3", &SurfaceCalculator::Triangle::v3);

    py::class_<SurfaceCalculator::Surface>(m, "Surface")
        .def_readwrite("vertices", &SurfaceCalculator::Surface::vertices)
        .def_readwrite("triangles", &SurfaceCalculator::Surface::triangles);

    py::class_<SurfaceCalculator>(m, "SurfaceCalculator")
        .def_static("calculate_sas", &SurfaceCalculator::calculateSAS,
                   py::arg("mol"), py::arg("probe_radius") = 1.4, py::arg("density") = 10)
        .def_static("calculate_molecular_surface", &SurfaceCalculator::calculateMolecularSurface,
                   py::arg("mol"), py::arg("probe_radius") = 1.4, py::arg("density") = 10)
        .def_static("calculate_vdw_surface", &SurfaceCalculator::calculateVDWSurface,
                   py::arg("mol"), py::arg("density") = 10);

    // GeometryCalculator class
    py::class_<GeometryCalculator>(m, "GeometryCalculator")
        .def_static("calculate_distance", &GeometryCalculator::calculateDistance)
        .def_static("calculate_angle", &GeometryCalculator::calculateAngle)
        .def_static("calculate_dihedral", &GeometryCalculator::calculateDihedral)
        .def_static("calculate_plane", &GeometryCalculator::calculatePlane)
        .def_static("distance_to_plane", &GeometryCalculator::distanceToPlane);

    // InteractionDetector classes
    py::class_<InteractionDetector::HydrogenBond>(m, "HydrogenBond")
        .def_readwrite("donor_idx", &InteractionDetector::HydrogenBond::donor_idx)
        .def_readwrite("acceptor_idx", &InteractionDetector::HydrogenBond::acceptor_idx)
        .def_readwrite("distance", &InteractionDetector::HydrogenBond::distance)
        .def_readwrite("angle", &InteractionDetector::HydrogenBond::angle);

    py::class_<InteractionDetector::HydrophobicContact>(m, "HydrophobicContact")
        .def_readwrite("atom1_idx", &InteractionDetector::HydrophobicContact::atom1_idx)
        .def_readwrite("atom2_idx", &InteractionDetector::HydrophobicContact::atom2_idx)
        .def_readwrite("distance", &InteractionDetector::HydrophobicContact::distance);

    py::class_<InteractionDetector::PiStacking>(m, "PiStacking")
        .def_readwrite("ring1_atoms", &InteractionDetector::PiStacking::ring1_atoms)
        .def_readwrite("ring2_atoms", &InteractionDetector::PiStacking::ring2_atoms)
        .def_readwrite("distance", &InteractionDetector::PiStacking::distance)
        .def_readwrite("angle", &InteractionDetector::PiStacking::angle);

    py::class_<InteractionDetector::SaltBridge>(m, "SaltBridge")
        .def_readwrite("positive_residue_idx", &InteractionDetector::SaltBridge::positive_residue_idx)
        .def_readwrite("negative_residue_idx", &InteractionDetector::SaltBridge::negative_residue_idx)
        .def_readwrite("distance", &InteractionDetector::SaltBridge::distance);

    py::class_<InteractionDetector>(m, "InteractionDetector")
        .def_static("detect_hydrogen_bonds", &InteractionDetector::detectHydrogenBonds,
                   py::arg("mol"), py::arg("max_distance") = 3.5, py::arg("min_angle") = 120.0)
        .def_static("detect_hydrophobic_contacts", &InteractionDetector::detectHydrophobicContacts,
                   py::arg("mol"), py::arg("max_distance") = 5.0)
        .def_static("detect_pi_stacking", &InteractionDetector::detectPiStacking,
                   py::arg("mol"), py::arg("max_distance") = 5.5)
        .def_static("detect_salt_bridges", &InteractionDetector::detectSaltBridges,
                   py::arg("mol"), py::arg("max_distance") = 4.0);
}
