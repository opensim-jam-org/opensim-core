#ifndef OPENSIM_MESH_DISTANCE_GRID_H_
#define OPENSIM_MESH_DISTANCE_GRID_H_

#include <OpenSim/Common/Object.h> 
#include <OpenSim/Simulation/osimSimulationDLL.h>
#include "SimTKcommon/internal/PolygonalMesh.h"
//#include <SimTKcommon.h>
//#include "WrapObject.h"

namespace OpenSim {

    //=============================================================================
    //=============================================================================
    /**
     * A class implementing a triangular mesh for path wrapping.
     *
     * @author Colin Smith
     *
     */
    class OSIMSIMULATION_API MeshDistanceGrid : public Object {
        OpenSim_DECLARE_CONCRETE_OBJECT(MeshDistanceGrid, Object);

    public:
        // Property declaration
        OpenSim_DECLARE_PROPERTY(mesh_file, std::string, "Path to the mesh file (.stl, .vtp, .obj).");
        OpenSim_DECLARE_LIST_PROPERTY_SIZE(resolution, int, 3, "Number of grid cells in the (x,y,z) directions.");
        OpenSim_DECLARE_PROPERTY(grid_pad, SimTK::Vec3, "Number of grid cells in the (x,y,z) directions.");

        // Constructors
        MeshDistanceGrid();
        
        void setMesh(SimTK::PolygonalMesh& aMesh);

        double calcSignedDistance(SimTK::Vec3 aPoint) const;
        SimTK::UnitVec3 calcNormal(SimTK::Vec3 aPoint) const;
        SimTK::Mat33 calcHessian(SimTK::Vec3 aPoint) const;
        
        SimTK::Vec3 findNearestSurfacePoint(SimTK::Vec3 aPoint, double tolerance = 1e-9) const;
        bool intersectsRay(SimTK::Vec3 origin, SimTK::UnitVec3 direction, double& distance) const;
        bool intersectsRayGrid(SimTK::Vec3 origin, SimTK::UnitVec3 direction, double& distance) const;
             
        int findTetID(SimTK::Vec3 aPoint) const;
        std::string getTetName(int tetID) const;

        SimTK::Vec3 getVertexPoint(Array<int> vert_ind) const;
        double getVertexSignedDistance(Array<int> vert_ind) const;
        Array<int> getQuadGridCell(SimTK::Vec3 aPoint) const;

        Array<int> getNumVertices() const { return _num_vertices; }
        Array<int> getNumQuadCells() const { return _num_quadcells; }

        SimTK::Vec3 getGridOrigin() const { return _grid_origin; }
        SimTK::Vec3 getGridDimensions() const { return _grid_dimensions; }
        SimTK::Vec3 getGridWidth() const { return _grid_width; }

    private:
        void constructProperties();
        void constructGrid();
        int roundUpToEven(double num) const;
        
        Array<Array<Array<Array<int>>>> getQuadCellVertices(Array<int> quad_ind) const;
        SimTK::Vec3 transformFrameToQuadCell(SimTK::Vec3 aPoint) const;
        SimTK::Vec3 transformQuadCellToFrame(SimTK::Vec3 aPoint, Array<int> quad_ind)  const;
        
        SimTK::Vector getTetVertDistance(SimTK::Vec3 aPoint, int tetID, Array<int>& order) const;
        SimTK::Vector computeCoefficents(SimTK::Vector d, Array<int> order) const;
        
        SimTK::PolygonalMesh _mesh;
        std::vector<SimTK::Matrix> _grid_distance;
        std::vector<SimTK::Matrix_<SimTK::Vec3>> _grid_points;
        SimTK::Vec3 _grid_origin;
        SimTK::Vec3 _grid_dimensions;
        SimTK::Vec3 _grid_width;
        SimTK::Vec3 _quadcell_width;
        Array<int> _num_vertices;        
        Array<int> _num_quadcells;
    };

} // namespace OpenSim

#endif // OPENSIM_MESH_DISTANCE_GRID_H_