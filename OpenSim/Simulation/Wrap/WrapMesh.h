#ifndef OPENSIM_WRAPMESH_H_
#define OPENSIM_WRAPMESH_H_

#include "WrapObject.h"
//#include <OpenSim/Simulation/Wrap/WrapObject.h>
#include <simmath/internal/ContactGeometry.h>
#include <SimTKcommon.h>
#include <vector>
#include "MeshDistanceGrid.h"

using SimTK::Vec3;

namespace OpenSim {

    class PathWrap;
    class WrapResult;

    //=============================================================================
    //=============================================================================
    /**
     * A class implementing a triangular mesh for path wrapping.
     *
     * @author Colin Smith
     * 
     */
    class OSIMSIMULATION_API WrapMesh : public WrapObject {
        OpenSim_DECLARE_CONCRETE_OBJECT(WrapMesh, WrapObject);

    public:
        // Property declaration
        OpenSim_DECLARE_PROPERTY(mesh_file, std::string, "Path to the mesh file (.stl, .vtp, .obj).");
        OpenSim_DECLARE_PROPERTY(num_knots, int, "Number of knots used to " 
            "discretize the wrapping path. The default value is 50.");
        OpenSim_DECLARE_PROPERTY(wrap_stiffness, double, "Stiffness of the springs "
            "connecting the knots. The default value is 1.0.");
        OpenSim_DECLARE_PROPERTY(contact_stiffness, double, "Stiffness of the springs "
            "preventing penetration of the knots into the mesh. The default value is 10.0.");
        OpenSim_DECLARE_PROPERTY(length_tolerance, double, "The tolerance on the change "
            "in path length that marks convergence. The default value is 1e-8.");
        OpenSim_DECLARE_PROPERTY(max_iterations, int, "The maximum number of iterations "
            "allowed when solving for path length. The default value is 20.");
        OpenSim_DECLARE_PROPERTY(damping, double, "The damping coefficient to "
            "damp the newton steps. The default value is 10.");
        OpenSim_DECLARE_PROPERTY(hessian_step, double, "The step size taken in the "
            "x,y,z directions. The default value is 10.");
        OpenSim_DECLARE_PROPERTY(max_knot_displacement, double, "The step size taken in the "
            "x,y,z directions. The default value is 10.");

        // Constructors
        WrapMesh();
        WrapMesh(const std::string& meshFilePath);
        //virtual ~WrapMesh();

        SimTK::PolygonalMesh loadPolyMesh(const std::string& meshFilePath);
        SimTK::PolygonalMesh initPolyMesh();

        std::string findMeshFile(const std::string& file);

        const char* getWrapTypeName() const override
        {
            static const char* wrapTypeName = "mesh";
            return wrapTypeName;
        }

        std::string getDimensionsString() const override;

        // Override the lineWrap method
        int wrapLine(const SimTK::State& s, SimTK::Vec3& aPoint1, SimTK::Vec3& aPoint2,
            const PathWrap& aPathWrap, WrapResult& aWrapResult, bool& aFlag) const override;

        // Load the mesh
        void loadMesh(const std::string& meshFilePath);

        //SimTK::Mat33 computeHessian(SimTK::Vec3 aPoint) const;

    protected:
        void constructProperties();

        /// Implement generateDecorations to draw geometry in visualizer
        void generateDecorations(bool fixed, const ModelDisplayHints& hints, const SimTK::State& state,
            SimTK::Array_<SimTK::DecorativeGeometry>& appendToThis) const override;

        void extendFinalizeFromProperties() override;

    private:
        SimTK::ContactGeometry::TriangleMesh _triangleMesh;
        bool _mesh_cached;
        MeshDistanceGrid _mesh_grid;

        // Helper methods
        void initializeKnots(const SimTK::Vec3& pointA, const SimTK::Vec3& pointB,
            SimTK::Vector_<Vec3>& knotPositions) const;
        double computePathLength(const SimTK::Vec3& aPoint1, const SimTK::Vec3& aPoint2, const SimTK::Vector_<Vec3>& knots) const;

        SimTK::Vector_<Vec3> solveBlockTridiagonal(
            SimTK::Vector_<SimTK::Mat33>& B_3d_mat, SimTK::Vector_<SimTK::Mat33>& A_3d_mat,
            SimTK::Vector_<SimTK::Mat33>& C_3d_mat, SimTK::Vector_<Vec3>& D_3d_mat) const;
    };

} // namespace OpenSim

#endif // OPENSIM_WRAPMESH_H_