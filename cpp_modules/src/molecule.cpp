#include "../include/molecule.h"
#include <cmath>
#include <algorithm>
#include <sstream>
#include <fstream>
#include <stdexcept>
#include <set>

namespace molviewer {

// Molecule implementation
void Molecule::addAtom(const Atom& atom) {
    atoms_.push_back(atom);
}

void Molecule::addBond(const Bond& bond) {
    bonds_.push_back(bond);
}

void Molecule::addSecondaryStructure(const SecondaryStructure& ss) {
    secondary_structures_.push_back(ss);
}

Vec3 Molecule::getCenterOfMass() const {
    if (atoms_.empty()) return Vec3();

    Vec3 center;
    for (const auto& atom : atoms_) {
        center = center + atom.coord;
    }
    return center / static_cast<double>(atoms_.size());
}

void Molecule::getBoundingBox(Vec3& min_coord, Vec3& max_coord) const {
    if (atoms_.empty()) {
        min_coord = Vec3();
        max_coord = Vec3();
        return;
    }

    min_coord = atoms_[0].coord;
    max_coord = atoms_[0].coord;

    for (const auto& atom : atoms_) {
        min_coord.x = std::min(min_coord.x, atom.coord.x);
        min_coord.y = std::min(min_coord.y, atom.coord.y);
        min_coord.z = std::min(min_coord.z, atom.coord.z);

        max_coord.x = std::max(max_coord.x, atom.coord.x);
        max_coord.y = std::max(max_coord.y, atom.coord.y);
        max_coord.z = std::max(max_coord.z, atom.coord.z);
    }
}

std::vector<int> Molecule::findAtomsInRadius(const Vec3& center, double radius) const {
    std::vector<int> result;
    double radius_sq = radius * radius;

    for (size_t i = 0; i < atoms_.size(); ++i) {
        Vec3 diff = atoms_[i].coord - center;
        double dist_sq = diff.dot(diff);
        if (dist_sq <= radius_sq) {
            result.push_back(static_cast<int>(i));
        }
    }

    return result;
}

double Molecule::calculateRMSD(const Molecule& mol1, const Molecule& mol2) {
    size_t n = std::min(mol1.getAtomCount(), mol2.getAtomCount());
    if (n == 0) return 0.0;

    double sum_sq = 0.0;
    for (size_t i = 0; i < n; ++i) {
        Vec3 diff = mol1.atoms_[i].coord - mol2.atoms_[i].coord;
        sum_sq += diff.dot(diff);
    }

    return std::sqrt(sum_sq / n);
}

void Molecule::detectBonds(double max_bond_length) {
    bonds_.clear();

    // Typical covalent radii (in Angstroms)
    std::unordered_map<std::string, double> covalent_radii = {
        {"H", 0.31}, {"C", 0.76}, {"N", 0.71}, {"O", 0.66}, {"S", 1.05},
        {"P", 1.07}, {"F", 0.57}, {"Cl", 1.02}, {"Br", 1.20}, {"I", 1.39}
    };

    for (size_t i = 0; i < atoms_.size(); ++i) {
        for (size_t j = i + 1; j < atoms_.size(); ++j) {
            const Atom& a1 = atoms_[i];
            const Atom& a2 = atoms_[j];

            // Skip if atoms are too far apart (optimization)
            double dist = a1.coord.distance(a2.coord);
            if (dist > max_bond_length) continue;

            // Get covalent radii
            double r1 = covalent_radii.count(a1.element) ? covalent_radii[a1.element] : 0.7;
            double r2 = covalent_radii.count(a2.element) ? covalent_radii[a2.element] : 0.7;

            // Bond exists if distance is less than sum of covalent radii + tolerance
            double bond_threshold = (r1 + r2) * 1.3;
            if (dist <= bond_threshold) {
                bonds_.push_back(Bond(static_cast<int>(i), static_cast<int>(j), 1));
            }
        }
    }
}

void Molecule::calculateSecondaryStructure() {
    // Simplified DSSP-like algorithm
    // This is a basic implementation - real DSSP is much more complex
    secondary_structures_.clear();

    std::vector<Atom*> ca_atoms;
    for (auto& atom : atoms_) {
        if (atom.name == "CA" && !atom.is_hetatm) {
            ca_atoms.push_back(&atom);
        }
    }

    if (ca_atoms.size() < 4) return;

    for (size_t i = 0; i < ca_atoms.size() - 3; ++i) {
        // Calculate dihedral angles (simplified)
        Vec3 v1 = ca_atoms[i + 1]->coord - ca_atoms[i]->coord;
        Vec3 v2 = ca_atoms[i + 2]->coord - ca_atoms[i + 1]->coord;
        Vec3 v3 = ca_atoms[i + 3]->coord - ca_atoms[i + 2]->coord;

        // Simple helix detection based on CA-CA distance patterns
        double d1 = v1.length();
        double d2 = v2.length();

        if (d1 > 3.6 && d1 < 4.0 && d2 > 3.6 && d2 < 4.0) {
            // Likely helix
            SecondaryStructure ss;
            ss.type = SSType::HELIX;
            ss.chain = ca_atoms[i]->chain;
            ss.start_resnum = ca_atoms[i]->resnum;
            ss.end_resnum = ca_atoms[i + 3]->resnum;
            secondary_structures_.push_back(ss);
        }
    }
}

// PDBParser implementation
Molecule PDBParser::parse(const std::string& pdb_content) {
    Molecule mol;
    std::istringstream stream(pdb_content);
    std::string line;

    while (std::getline(stream, line)) {
        if (line.empty()) continue;

        std::string record = line.substr(0, 6);
        // Trim spaces
        record.erase(record.find_last_not_of(" \t\n\r") + 1);

        if (record == "ATOM") {
            mol.addAtom(parseAtomLine(line, false));
        } else if (record == "HETATM") {
            mol.addAtom(parseAtomLine(line, true));
        } else if (record == "HELIX") {
            mol.addSecondaryStructure(parseHelixLine(line));
        } else if (record == "SHEET") {
            mol.addSecondaryStructure(parseSheetLine(line));
        }
    }

    // Auto-detect bonds if none were specified
    if (mol.getBondCount() == 0) {
        mol.detectBonds();
    }

    return mol;
}

Molecule PDBParser::parseFile(const std::string& filename) {
    std::ifstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Cannot open file: " + filename);
    }

    std::string content((std::istreambuf_iterator<char>(file)),
                        std::istreambuf_iterator<char>());
    return parse(content);
}

Atom PDBParser::parseAtomLine(const std::string& line, bool is_hetatm) {
    Atom atom;
    atom.is_hetatm = is_hetatm;

    if (line.length() < 54) return atom;

    try {
        // Serial number (columns 7-11)
        if (line.length() >= 11) {
            std::string serial_str = line.substr(6, 5);
            atom.serial = std::stoi(serial_str);
        }

        // Atom name (columns 13-16)
        if (line.length() >= 16) {
            atom.name = line.substr(12, 4);
            // Trim spaces
            atom.name.erase(0, atom.name.find_first_not_of(" "));
            atom.name.erase(atom.name.find_last_not_of(" ") + 1);
        }

        // Residue name (columns 18-20)
        if (line.length() >= 20) {
            atom.resname = line.substr(17, 3);
            atom.resname.erase(0, atom.resname.find_first_not_of(" "));
            atom.resname.erase(atom.resname.find_last_not_of(" ") + 1);
        }

        // Chain (column 22)
        if (line.length() >= 22) {
            atom.chain = line.substr(21, 1);
        }

        // Residue number (columns 23-26)
        if (line.length() >= 26) {
            std::string resnum_str = line.substr(22, 4);
            atom.resnum = std::stoi(resnum_str);
        }

        // Coordinates (columns 31-54)
        if (line.length() >= 54) {
            atom.coord.x = std::stod(line.substr(30, 8));
            atom.coord.y = std::stod(line.substr(38, 8));
            atom.coord.z = std::stod(line.substr(46, 8));
        }

        // Occupancy (columns 55-60)
        if (line.length() >= 60) {
            atom.occupancy = std::stod(line.substr(54, 6));
        }

        // Temperature factor (columns 61-66)
        if (line.length() >= 66) {
            atom.tempFactor = std::stod(line.substr(60, 6));
        }

        // Element symbol (columns 77-78)
        if (line.length() >= 78) {
            atom.element = line.substr(76, 2);
            atom.element.erase(0, atom.element.find_first_not_of(" "));
            atom.element.erase(atom.element.find_last_not_of(" ") + 1);
        } else {
            // Guess element from atom name
            atom.element = atom.name.substr(0, 1);
        }

    } catch (const std::exception& e) {
        // Return partially parsed atom on error
    }

    return atom;
}

SecondaryStructure PDBParser::parseHelixLine(const std::string& line) {
    SecondaryStructure ss;
    ss.type = SSType::HELIX;

    if (line.length() >= 38) {
        ss.chain = line.substr(19, 1);
        ss.start_resnum = std::stoi(line.substr(21, 4));
        ss.end_resnum = std::stoi(line.substr(33, 4));
    }

    return ss;
}

SecondaryStructure PDBParser::parseSheetLine(const std::string& line) {
    SecondaryStructure ss;
    ss.type = SSType::SHEET;

    if (line.length() >= 38) {
        ss.chain = line.substr(21, 1);
        ss.start_resnum = std::stoi(line.substr(22, 4));
        ss.end_resnum = std::stoi(line.substr(33, 4));
    }

    return ss;
}

// SurfaceCalculator implementation
double SurfaceCalculator::getVDWRadius(const std::string& element) {
    static std::unordered_map<std::string, double> vdw_radii = {
        {"H", 1.20}, {"C", 1.70}, {"N", 1.55}, {"O", 1.52}, {"S", 1.80},
        {"P", 1.80}, {"F", 1.47}, {"Cl", 1.75}, {"Br", 1.85}, {"I", 1.98}
    };

    auto it = vdw_radii.find(element);
    return it != vdw_radii.end() ? it->second : 1.70; // Default to carbon
}

std::vector<Vec3> SurfaceCalculator::generateSpherePoints(int density) {
    std::vector<Vec3> points;
    int n_points = density * density;

    // Fibonacci sphere algorithm
    double golden_ratio = (1.0 + std::sqrt(5.0)) / 2.0;
    double angle_increment = 2.0 * M_PI * golden_ratio;

    for (int i = 0; i < n_points; ++i) {
        double t = static_cast<double>(i) / n_points;
        double inclination = std::acos(1.0 - 2.0 * t);
        double azimuth = angle_increment * i;

        double x = std::sin(inclination) * std::cos(azimuth);
        double y = std::sin(inclination) * std::sin(azimuth);
        double z = std::cos(inclination);

        points.push_back(Vec3(x, y, z));
    }

    return points;
}

SurfaceCalculator::Surface SurfaceCalculator::calculateSAS(
    const Molecule& mol, double probe_radius, int density) {

    Surface surface;
    const auto& atoms = mol.getAtoms();
    auto sphere_points = generateSpherePoints(density);

    for (size_t i = 0; i < atoms.size(); ++i) {
        const Atom& atom = atoms[i];
        double radius = getVDWRadius(atom.element) + probe_radius;

        for (const auto& sp : sphere_points) {
            Vec3 point = atom.coord + (sp * radius);

            // Check if point is accessible (not inside any other atom)
            bool accessible = true;
            for (size_t j = 0; j < atoms.size(); ++j) {
                if (i == j) continue;

                const Atom& other = atoms[j];
                double other_radius = getVDWRadius(other.element) + probe_radius;
                double dist = point.distance(other.coord);

                if (dist < other_radius) {
                    accessible = false;
                    break;
                }
            }

            if (accessible) {
                SurfacePoint surface_point;
                surface_point.position = point;
                surface_point.normal = (point - atom.coord).normalize();
                surface_point.atom_idx = static_cast<int>(i);
                surface.vertices.push_back(surface_point);
            }
        }
    }

    // Generate triangles using a simple approach (can be improved with Delaunay)
    // For now, just create a basic triangulation
    for (size_t i = 0; i + 2 < surface.vertices.size(); i += 3) {
        Triangle tri;
        tri.v1 = static_cast<int>(i);
        tri.v2 = static_cast<int>(i + 1);
        tri.v3 = static_cast<int>(i + 2);
        surface.triangles.push_back(tri);
    }

    return surface;
}

SurfaceCalculator::Surface SurfaceCalculator::calculateMolecularSurface(
    const Molecule& mol, double probe_radius, int density) {
    // Simplified version - in reality, this is the Connolly surface algorithm
    return calculateSAS(mol, probe_radius, density);
}

SurfaceCalculator::Surface SurfaceCalculator::calculateVDWSurface(
    const Molecule& mol, int density) {
    return calculateSAS(mol, 0.0, density);
}

// GeometryCalculator implementation
double GeometryCalculator::calculateDistance(const Atom& a1, const Atom& a2) {
    return a1.coord.distance(a2.coord);
}

double GeometryCalculator::calculateAngle(const Atom& a1, const Atom& a2, const Atom& a3) {
    Vec3 v1 = a1.coord - a2.coord;
    Vec3 v2 = a3.coord - a2.coord;

    double dot = v1.dot(v2);
    double len1 = v1.length();
    double len2 = v2.length();

    if (len1 < 1e-10 || len2 < 1e-10) return 0.0;

    double cos_angle = dot / (len1 * len2);
    cos_angle = std::max(-1.0, std::min(1.0, cos_angle)); // Clamp to [-1, 1]

    return std::acos(cos_angle) * 180.0 / M_PI;
}

double GeometryCalculator::calculateDihedral(const Atom& a1, const Atom& a2,
                                             const Atom& a3, const Atom& a4) {
    Vec3 b1 = a2.coord - a1.coord;
    Vec3 b2 = a3.coord - a2.coord;
    Vec3 b3 = a4.coord - a3.coord;

    Vec3 n1 = b1.cross(b2).normalize();
    Vec3 n2 = b2.cross(b3).normalize();

    double cos_angle = n1.dot(n2);
    cos_angle = std::max(-1.0, std::min(1.0, cos_angle));

    double angle = std::acos(cos_angle) * 180.0 / M_PI;

    // Determine sign
    Vec3 m1 = n1.cross(b2.normalize());
    if (m1.dot(n2) < 0) {
        angle = -angle;
    }

    return angle;
}

std::array<double, 4> GeometryCalculator::calculatePlane(const Vec3& p1, const Vec3& p2, const Vec3& p3) {
    Vec3 v1 = p2 - p1;
    Vec3 v2 = p3 - p1;
    Vec3 normal = v1.cross(v2).normalize();

    double d = -(normal.x * p1.x + normal.y * p1.y + normal.z * p1.z);

    return {normal.x, normal.y, normal.z, d};
}

double GeometryCalculator::distanceToPlane(const Vec3& point, const std::array<double, 4>& plane) {
    return std::abs(plane[0] * point.x + plane[1] * point.y + plane[2] * point.z + plane[3]);
}

// InteractionDetector implementation
std::vector<InteractionDetector::HydrogenBond> InteractionDetector::detectHydrogenBonds(
    const Molecule& mol, double max_distance, double min_angle) {

    std::vector<HydrogenBond> bonds;
    const auto& atoms = mol.getAtoms();

    // Simplified H-bond detection
    for (size_t i = 0; i < atoms.size(); ++i) {
        const Atom& donor = atoms[i];
        if (donor.element != "N" && donor.element != "O") continue;

        for (size_t j = 0; j < atoms.size(); ++j) {
            if (i == j) continue;

            const Atom& acceptor = atoms[j];
            if (acceptor.element != "O" && acceptor.element != "N") continue;

            double dist = donor.coord.distance(acceptor.coord);
            if (dist <= max_distance && dist >= 2.5) {
                HydrogenBond hbond;
                hbond.donor_idx = static_cast<int>(i);
                hbond.acceptor_idx = static_cast<int>(j);
                hbond.distance = dist;
                hbond.angle = 180.0; // Simplified - would need H position for accurate angle

                bonds.push_back(hbond);
            }
        }
    }

    return bonds;
}

std::vector<InteractionDetector::HydrophobicContact> InteractionDetector::detectHydrophobicContacts(
    const Molecule& mol, double max_distance) {

    std::vector<HydrophobicContact> contacts;
    const auto& atoms = mol.getAtoms();

    std::set<std::string> hydrophobic_residues = {"ALA", "VAL", "LEU", "ILE", "MET", "PHE", "TRP", "PRO"};

    for (size_t i = 0; i < atoms.size(); ++i) {
        const Atom& a1 = atoms[i];
        if (hydrophobic_residues.find(a1.resname) == hydrophobic_residues.end()) continue;
        if (a1.element != "C") continue;

        for (size_t j = i + 1; j < atoms.size(); ++j) {
            const Atom& a2 = atoms[j];
            if (hydrophobic_residues.find(a2.resname) == hydrophobic_residues.end()) continue;
            if (a2.element != "C") continue;

            double dist = a1.coord.distance(a2.coord);
            if (dist >= 3.5 && dist <= max_distance) {
                HydrophobicContact contact;
                contact.atom1_idx = static_cast<int>(i);
                contact.atom2_idx = static_cast<int>(j);
                contact.distance = dist;
                contacts.push_back(contact);
            }
        }
    }

    return contacts;
}

std::vector<InteractionDetector::PiStacking> InteractionDetector::detectPiStacking(
    const Molecule& mol, double max_distance) {

    std::vector<PiStacking> stackings;
    // Simplified implementation - real implementation would detect aromatic rings
    return stackings;
}

std::vector<InteractionDetector::SaltBridge> InteractionDetector::detectSaltBridges(
    const Molecule& mol, double max_distance) {

    std::vector<SaltBridge> bridges;
    // Implementation would detect charged residues and their interactions
    return bridges;
}

} // namespace molviewer
