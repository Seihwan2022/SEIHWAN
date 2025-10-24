#ifndef MOLECULE_H
#define MOLECULE_H

#include <vector>
#include <string>
#include <unordered_map>
#include <memory>
#include <array>

namespace molviewer {

// 3D Vector class for coordinates and calculations
struct Vec3 {
    double x, y, z;

    Vec3() : x(0), y(0), z(0) {}
    Vec3(double x_, double y_, double z_) : x(x_), y(y_), z(z_) {}

    Vec3 operator+(const Vec3& other) const {
        return Vec3(x + other.x, y + other.y, z + other.z);
    }

    Vec3 operator-(const Vec3& other) const {
        return Vec3(x - other.x, y - other.y, z - other.z);
    }

    Vec3 operator*(double scalar) const {
        return Vec3(x * scalar, y * scalar, z * scalar);
    }

    Vec3 operator/(double scalar) const {
        return Vec3(x / scalar, y / scalar, z / scalar);
    }

    double dot(const Vec3& other) const {
        return x * other.x + y * other.y + z * other.z;
    }

    Vec3 cross(const Vec3& other) const {
        return Vec3(
            y * other.z - z * other.y,
            z * other.x - x * other.z,
            x * other.y - y * other.x
        );
    }

    double length() const {
        return std::sqrt(x * x + y * y + z * z);
    }

    Vec3 normalize() const {
        double len = length();
        if (len < 1e-10) return Vec3(0, 0, 0);
        return Vec3(x / len, y / len, z / len);
    }

    double distance(const Vec3& other) const {
        return (*this - other).length();
    }
};

// Atom structure
struct Atom {
    int serial;
    std::string name;
    std::string element;
    std::string resname;
    std::string chain;
    int resnum;
    Vec3 coord;
    double occupancy;
    double tempFactor;
    bool is_hetatm;

    Atom() : serial(0), resnum(0), occupancy(1.0), tempFactor(0.0), is_hetatm(false) {}
};

// Bond structure
struct Bond {
    int atom1_idx;
    int atom2_idx;
    int order; // 1=single, 2=double, 3=triple

    Bond(int a1, int a2, int o = 1) : atom1_idx(a1), atom2_idx(a2), order(o) {}
};

// Secondary structure information
enum class SSType {
    COIL,
    HELIX,
    SHEET,
    TURN
};

struct SecondaryStructure {
    SSType type;
    std::string chain;
    int start_resnum;
    int end_resnum;
};

// Molecule class
class Molecule {
public:
    Molecule() {}

    void addAtom(const Atom& atom);
    void addBond(const Bond& bond);
    void addSecondaryStructure(const SecondaryStructure& ss);

    const std::vector<Atom>& getAtoms() const { return atoms_; }
    const std::vector<Bond>& getBonds() const { return bonds_; }
    const std::vector<SecondaryStructure>& getSecondaryStructures() const { return secondary_structures_; }

    size_t getAtomCount() const { return atoms_.size(); }
    size_t getBondCount() const { return bonds_.size(); }

    // Calculate center of mass
    Vec3 getCenterOfMass() const;

    // Get bounding box
    void getBoundingBox(Vec3& min_coord, Vec3& max_coord) const;

    // Find atoms within radius of a point
    std::vector<int> findAtomsInRadius(const Vec3& center, double radius) const;

    // Calculate RMSD between two molecules
    static double calculateRMSD(const Molecule& mol1, const Molecule& mol2);

    // Detect bonds automatically based on distance
    void detectBonds(double max_bond_length = 1.8);

    // Calculate secondary structure (simplified DSSP-like)
    void calculateSecondaryStructure();

private:
    std::vector<Atom> atoms_;
    std::vector<Bond> bonds_;
    std::vector<SecondaryStructure> secondary_structures_;
};

// PDB Parser
class PDBParser {
public:
    static Molecule parse(const std::string& pdb_content);
    static Molecule parseFile(const std::string& filename);

private:
    static Atom parseAtomLine(const std::string& line, bool is_hetatm);
    static SecondaryStructure parseHelixLine(const std::string& line);
    static SecondaryStructure parseSheetLine(const std::string& line);
};

// Molecular surface calculation using MSMS-like algorithm
class SurfaceCalculator {
public:
    struct SurfacePoint {
        Vec3 position;
        Vec3 normal;
        int atom_idx;
    };

    struct Triangle {
        int v1, v2, v3; // indices into vertex array
    };

    struct Surface {
        std::vector<SurfacePoint> vertices;
        std::vector<Triangle> triangles;
    };

    // Calculate Solvent Accessible Surface (SAS)
    static Surface calculateSAS(const Molecule& mol, double probe_radius = 1.4, int density = 10);

    // Calculate Molecular Surface (Connolly surface)
    static Surface calculateMolecularSurface(const Molecule& mol, double probe_radius = 1.4, int density = 10);

    // Calculate van der Waals surface
    static Surface calculateVDWSurface(const Molecule& mol, int density = 10);

private:
    static double getVDWRadius(const std::string& element);
    static std::vector<Vec3> generateSpherePoints(int density);
};

// Geometry calculations
class GeometryCalculator {
public:
    // Calculate distance between two atoms
    static double calculateDistance(const Atom& a1, const Atom& a2);

    // Calculate angle between three atoms (in degrees)
    static double calculateAngle(const Atom& a1, const Atom& a2, const Atom& a3);

    // Calculate dihedral angle between four atoms (in degrees)
    static double calculateDihedral(const Atom& a1, const Atom& a2, const Atom& a3, const Atom& a4);

    // Calculate plane equation from three points
    static std::array<double, 4> calculatePlane(const Vec3& p1, const Vec3& p2, const Vec3& p3);

    // Calculate distance from point to plane
    static double distanceToPlane(const Vec3& point, const std::array<double, 4>& plane);
};

// Interaction detection
class InteractionDetector {
public:
    struct HydrogenBond {
        int donor_idx;
        int acceptor_idx;
        double distance;
        double angle;
    };

    struct HydrophobicContact {
        int atom1_idx;
        int atom2_idx;
        double distance;
    };

    struct PiStacking {
        std::vector<int> ring1_atoms;
        std::vector<int> ring2_atoms;
        double distance;
        double angle;
    };

    struct SaltBridge {
        int positive_residue_idx;
        int negative_residue_idx;
        double distance;
    };

    static std::vector<HydrogenBond> detectHydrogenBonds(const Molecule& mol,
                                                          double max_distance = 3.5,
                                                          double min_angle = 120.0);

    static std::vector<HydrophobicContact> detectHydrophobicContacts(const Molecule& mol,
                                                                      double max_distance = 5.0);

    static std::vector<PiStacking> detectPiStacking(const Molecule& mol,
                                                     double max_distance = 5.5);

    static std::vector<SaltBridge> detectSaltBridges(const Molecule& mol,
                                                      double max_distance = 4.0);
};

} // namespace molviewer

#endif // MOLECULE_H
