#include "MeshDistanceGrid.h"
#include <simmath/internal/ContactGeometry.h>
#include <OpenSim/Common/Exception.h>
//#include <SimTKcommon.h>
//#include <vector>

//using SimTK::Vec3;

namespace OpenSim {

    // Default constructor
     

    MeshDistanceGrid::MeshDistanceGrid() {
        constructProperties();
    }
    
    
    // Define constructProperties
    void MeshDistanceGrid::constructProperties() {
        constructProperty_mesh_file("");
        OpenSim::Array<int> resolution(50, 3);
        constructProperty_resolution(resolution);
        constructProperty_grid_pad(SimTK::Vec3(-1));
    }
    
    void MeshDistanceGrid::setMesh(SimTK::PolygonalMesh& aMesh) {
        _mesh = aMesh;
        constructGrid();
    }
   
    void MeshDistanceGrid::constructGrid() {

        auto cnt_mesh = SimTK::ContactGeometry::TriangleMesh(_mesh);

        SimTK::Vec3 vert0 = _mesh.getVertexPosition(0);
        double min_x = vert0(0);
        double max_x = vert0(0);

        double min_y = vert0(1);
        double max_y = vert0(1);

        double min_z = vert0(2);
        double max_z = vert0(2);

        for (int i = 0; i < _mesh.getNumVertices(); ++i) {
            SimTK::Vec3 vert = _mesh.getVertexPosition(i);

            if (vert(0) > max_x) { max_x = vert(0); }
            if (vert(0) < min_x) { min_x = vert(0); }

            if (vert(1) > max_y) { max_y = vert(1); }
            if (vert(1) < min_y) { min_y = vert(1); }

            if (vert(2) > max_z) { max_z = vert(2); }
            if (vert(2) < min_z) { min_z = vert(2); }
        }

        // Compute Grid padding
        if (get_grid_pad() == SimTK::Vec3(-1)) {
            double mesh_wx = max_x - min_x;
            double mesh_wy = max_y - min_y;
            double mesh_wz = max_z - min_z;

            SimTK::Vec3 pad(mesh_wx / 4.0, mesh_wy / 4.0, mesh_wz / 4.0);

            set_grid_pad(pad);
        }

        double wx = max_x - min_x + 2 * get_grid_pad()(0);
        double wy = max_y - min_y + 2 * get_grid_pad()(1);
        double wz = max_z - min_z + 2 * get_grid_pad()(2);

        _grid_dimensions = SimTK::Vec3(wx, wy, wz);

        _grid_origin = SimTK::Vec3(min_x - get_grid_pad()(0),
            min_y - get_grid_pad()(1), min_z - get_grid_pad()(2));

        int num_cells_x = roundUpToEven(get_resolution(0));
        int num_cells_y = roundUpToEven(get_resolution(1));
        int num_cells_z = roundUpToEven(get_resolution(2));

        _num_quadcells.setSize(3);
        _num_quadcells[0] = num_cells_x / 2;
        _num_quadcells[1] = num_cells_y / 2;
        _num_quadcells[2] = num_cells_z / 2;

        _grid_width(0) = wx / num_cells_x;
        _grid_width(1) = wy / num_cells_y;
        _grid_width(2) = wz / num_cells_z;

        _quadcell_width = 2 * _grid_width;

        _num_vertices.setSize(3);
        _num_vertices[0] = num_cells_x + 1;
        _num_vertices[1] = num_cells_y + 1;
        _num_vertices[2] = num_cells_z + 1;
                     
        _grid_distance.resize(_num_vertices[0]);
        _grid_points.resize(_num_vertices[0]);
        
        for (int x = 0; x < _num_vertices[0]; ++x) {
            SimTK::Matrix yz_slice(_num_vertices[1], _num_vertices[2], 0.0); 
            SimTK::Matrix_<SimTK::Vec3> yz_slice_pts(_num_vertices[1], _num_vertices[2], SimTK::Vec3(0.0));
            
            for (int y = 0; y < _num_vertices[1]; ++y) {
                for (int z = 0; z < _num_vertices[2]; ++z) {
                    
                    double px = _grid_origin(0) + x * _grid_width(0);
                    double py = _grid_origin(1) + y * _grid_width(1);
                    double pz = _grid_origin(2) + z * _grid_width(2);

                    SimTK::Vec3 vert_pt(px,py,pz);
                    yz_slice_pts.set(y, z, vert_pt);


                    bool inside;
                    SimTK::UnitVec3 normal;
                    SimTK::Vec3 surf_pt = cnt_mesh.findNearestPoint(vert_pt, inside, normal);
                    double vert_distance = (surf_pt - vert_pt).norm();

                    if (inside) {
                        vert_distance = -vert_distance;
                    }
                    yz_slice.set(y, z, vert_distance);
                }
            }
            _grid_points[x] = yz_slice_pts;
            _grid_distance[x] = yz_slice;
        }
    }

    double MeshDistanceGrid::calcSignedDistance(SimTK::Vec3 aPoint) const {
        int tetID = findTetID(aPoint);
        Array<int> order;
        SimTK::Vector d = getTetVertDistance(aPoint, tetID, order);
        SimTK::Vector a = computeCoefficents(d, order);

        SimTK::Vec3 cPoint = transformFrameToQuadCell(aPoint);

        double px = cPoint(0);
        double py = cPoint(1);
        double pz = cPoint(2);

        double distance = a(0) * px * px + a(1) * py * py + a(2) * pz * pz +
            a(3) * py * pz + a(4) * px * pz + a(5) * px * py + a(6) * px +
            a(7) * py + a(8) * pz + a(9);

        return distance;
    }

    SimTK::UnitVec3 MeshDistanceGrid::calcNormal(SimTK::Vec3 aPoint) const {
        int tetID = findTetID(aPoint);
        Array<int> order;
        SimTK::Vector d = getTetVertDistance(aPoint, tetID, order);
        SimTK::Vector a = computeCoefficents(d, order);

        SimTK::Vec3 cPoint = transformFrameToQuadCell(aPoint);

        double dx = cPoint(0);
        double dy = cPoint(1);
        double dz = cPoint(2);

        SimTK::Vec3 normal(0);
        normal(0) = 2 * a[0] * dx + a[5] * dy + a[4] * dz + a[6];
        normal(1) = 2 * a[1] * dy + a[5] * dx + a[3] * dz + a[7];
        normal(2) = 2 * a[2] * dz + a[4] * dx + a[3] * dy + a[8];
            
        //Transform normal vector from cell to frame
        for (int i = 0; i < 3; ++i) {
            normal(i) = normal(i) * _quadcell_width(i);
        }

        SimTK::UnitVec3 unitnormal(normal.normalize());

        return unitnormal;
    }

    // Hessian is computed in cell coordinates and converted to
      // local coordinates using
      //
      // d^2 f(x)      -1 T  d^2 f(c)   -1
      // -------- =   A      --------  A
      //   d x^2              d c^2
      //
      // where x = A c + b
      //

    // With respect to cell coordinates,
      //
      //            [ 2 a0   a5    a4  ]
      // d^2 f(c)   [                  ]
      // -------- = [  a5   2 a1   a3  ]
      //   d c^2    [                  ]
      //            [  a4    a3   2 a2 ]

    SimTK::Mat33 MeshDistanceGrid::calcHessian(SimTK::Vec3 aPoint) const {
        int tetID = findTetID(aPoint);
        Array<int> order;
        SimTK::Vector d = getTetVertDistance(aPoint, tetID, order);
        SimTK::Vector a = computeCoefficents(d, order);

        SimTK::Mat33 hessian(0.0);

        hessian(0, 0) = 2 * a(0);
        hessian(0, 1) = a(5);
        hessian(0, 2) = a(4);

        hessian(1, 0) = a(5);
        hessian(1, 1) = 2 * a(1);
        hessian(1, 2) = a(3);

        hessian(2, 0) = a(4);
        hessian(2, 1) = a(3);
        hessian(2, 2) = 2 * a(2);

        //convert from quad cell to frame

        SimTK::Mat33 A(0.0);

        A(0, 0) = _quadcell_width(0);
        A(1, 1) = _quadcell_width(1);
        A(2, 2) = _quadcell_width(2);

        SimTK::Mat33 frame_hessian = A.transpose() * hessian * A;

        return frame_hessian;
    }

    Array<int> MeshDistanceGrid::getQuadGridCell(SimTK::Vec3 aPoint) const {

        aPoint = aPoint - _grid_origin;

        if (aPoint(0) < 0 || aPoint(1) < 0 || aPoint(2) < 0) {
           OPENSIM_THROW(Exception, "Point Outside Grid: " + aPoint.toString());
        }

        if (aPoint(0) > _grid_dimensions(0) || aPoint(1) > _grid_dimensions(1) || aPoint(2) > _grid_dimensions(2)) {
            OPENSIM_THROW(Exception, "Point Outside Grid: " + aPoint.toString());
        }


        Array<int> quad_index(0, 3, 3);

        quad_index[0] = std::floor(aPoint(0) / (_quadcell_width(0)));
        quad_index[1] = std::floor(aPoint(1) / (_quadcell_width(1)));
        quad_index[2] = std::floor(aPoint(2) / (_quadcell_width(2)));

        //Check for grid boundary
        for (int i = 0; i < 3; ++i) {            
            if (quad_index[i] == _num_quadcells[i]){
                quad_index[i] = _num_quadcells[i] - 1;
            }            
        }

        return quad_index;
    }

    Array<Array<Array<Array<int>>>> MeshDistanceGrid::getQuadCellVertices(Array<int> quad_ind) const {

        Array<Array<Array<Array<int>>>> vert_ind;
        vert_ind.setSize(3);        

        for (int x = 0; x < 3; ++x) {
            vert_ind[x].setSize(3);
            for (int y = 0; y < 3; ++y) {
                vert_ind[x][y].setSize(3);
                for (int z = 0; z < 3; ++z) {
                    vert_ind[x][y][z].setSize(3);
                    vert_ind[x][y][z][0] = quad_ind[0] * 2 + x;
                    vert_ind[x][y][z][1] = quad_ind[1] * 2 + y;
                    vert_ind[x][y][z][2] = quad_ind[2] * 2 + z;
                }
            }
        } 
        return vert_ind;
    }

    SimTK::Vec3 MeshDistanceGrid::transformFrameToQuadCell(SimTK::Vec3 aPoint) const {

        Array<int> quad_ind = getQuadGridCell(aPoint);

        SimTK::Vec3 cPoint(0);

        aPoint = aPoint - _grid_origin;

        for (int i = 0; i < 3; ++i) {
            cPoint(i) = (aPoint(i) - quad_ind[i] * _quadcell_width(i)) / (_quadcell_width(i));
        }

        return cPoint;       
    }

    SimTK::Vec3 MeshDistanceGrid::transformQuadCellToFrame(SimTK::Vec3 cPoint, Array<int> quad_ind) const {

        SimTK::Vec3 aPoint(0);

        for (int i = 0; i < 3; ++i) {
            aPoint(i) = cPoint(i)* _quadcell_width(i) + (quad_ind[i] * _quadcell_width(i));
        }

        aPoint = aPoint + _grid_origin;

        return aPoint;

    }

    int MeshDistanceGrid::findTetID(SimTK::Vec3 aPoint) const {

        SimTK::Vec3 cPoint = transformFrameToQuadCell(aPoint);

        double x = cPoint(0);
        double y = cPoint(1);
        double z = cPoint(2);

        if (y >= z) {
            if (x >= z) {
                if (x >= y) {
                    return 0; //TET0516
                }
                else {
                    return 1; //TET0456
                }
            }
            else {
                return 2; //TET0746
            }
        }
        else {
            if (x >= y) {
                if (x >= z) {
                    return 3; //TET0126
                }
                else {
                    return 4; //TET0236
                }
            }
            else {
                return 5; //TET0376
            }
        }        
    }

    std::string MeshDistanceGrid::getTetName(int tetID) const {
        if (tetID == 0){
            return "TET0516";
        }
        else if (tetID == 1) {
            return "TET0456";
        }
        else if (tetID == 2) {
            return "TET0746";
        }
        else if (tetID == 3) {
            return "TET0126";
        }
        else if (tetID == 4) {
            return "TET0236";
        }
        else if (tetID == 5) {
            return "TET0376";
        }
        else {
            OPENSIM_THROW(Exception,"tetID must be greater than or equal to 0 and less than 6.");
        }
    }

    SimTK::Vector MeshDistanceGrid::getTetVertDistance(SimTK::Vec3 aPoint, int tetID, Array<int>& order) const {
        Array<int> quad_ind = getQuadGridCell(aPoint);
        Array<Array<Array<Array<int>>>> quad_verts = getQuadCellVertices(quad_ind);
        SimTK::Vector d(10);
        order.setSize(3);


        //std::cout << aPoint << " " << tetID <<std::endl;
        /*
        std::cout << quad_verts[0][2][1] << std::endl;

        
        std::cout << "grid distance" << std::endl;
        std::cout << _grid_distance[0][0][0] << std::endl;
        std::cout << _grid_distance[1][1][0] << std::endl;
        
        std::cout << "quad distance" << std::endl;
        std::cout << quad_verts[0][0][0] << std::endl;
        std::cout << quad_verts[1][1][0] << std::endl;
        */
        if (tetID == 0) {//TET0516 -  0156
            order[0] = 0; order[1] = 1; order[2] = 2;
            //order[0] = 0; order[1] = 1; order[2] = 2;
            /*d(0) = _grid_distance[quad_verts[0][0][0][0]](quad_verts[0][0][0][1])(quad_verts[0][0][0][2]);
            d(1) = _grid_distance[quad_verts[2][0][0][0]](quad_verts[2][0][0][1])(quad_verts[2][0][0][2]);
            d(2) = _grid_distance[quad_verts[2][2][0][0]](quad_verts[2][2][0][1])(quad_verts[2][2][0][2]);
            d(3) = _grid_distance[quad_verts[2][2][2][0]](quad_verts[2][2][2][1])(quad_verts[2][2][2][2]);
            d(4) = _grid_distance[quad_verts[1][0][0][0]](quad_verts[1][0][0][1])(quad_verts[1][0][0][2]);
            d(5) = _grid_distance[quad_verts[2][1][0][0]](quad_verts[2][1][0][1])(quad_verts[2][1][0][2]);
            d(6) = _grid_distance[quad_verts[2][2][1][0]](quad_verts[2][2][1][1])(quad_verts[2][2][1][2]);
            d(7) = _grid_distance[quad_verts[1][1][0][0]](quad_verts[1][1][0][1])(quad_verts[1][1][0][2]);
            d(8) = _grid_distance[quad_verts[2][1][1][0]](quad_verts[2][1][1][1])(quad_verts[2][1][1][2]);
            d(9) = _grid_distance[quad_verts[1][1][1][0]](quad_verts[1][1][1][1])(quad_verts[1][1][1][2]);*/

            d(0) = _grid_distance[quad_verts[0][0][0][0]](quad_verts[0][0][0][2])(quad_verts[0][0][0][1]);
            d(1) = _grid_distance[quad_verts[2][0][0][0]](quad_verts[2][0][0][2])(quad_verts[2][0][0][1]);
            d(2) = _grid_distance[quad_verts[2][2][0][0]](quad_verts[2][2][0][2])(quad_verts[2][2][0][1]);
            d(3) = _grid_distance[quad_verts[2][2][2][0]](quad_verts[2][2][2][2])(quad_verts[2][2][2][1]);
            d(4) = _grid_distance[quad_verts[1][0][0][0]](quad_verts[1][0][0][2])(quad_verts[1][0][0][1]);
            d(5) = _grid_distance[quad_verts[2][1][0][0]](quad_verts[2][1][0][2])(quad_verts[2][1][0][1]);
            d(6) = _grid_distance[quad_verts[2][2][1][0]](quad_verts[2][2][1][2])(quad_verts[2][2][1][1]);
            d(7) = _grid_distance[quad_verts[1][1][0][0]](quad_verts[1][1][0][2])(quad_verts[1][1][0][1]);
            d(8) = _grid_distance[quad_verts[2][1][1][0]](quad_verts[2][1][1][2])(quad_verts[2][1][1][1]);
            d(9) = _grid_distance[quad_verts[1][1][1][0]](quad_verts[1][1][1][2])(quad_verts[1][1][1][1]);
        }
        else if (tetID == 1) {//TET0456
            order[0] = 1; order[1] = 0; order[2] = 2;
            //order[0] = 0; order[1] = 1; order[2] = 2;
            /*d(0) = _grid_distance[quad_verts[0][0][0][0]](quad_verts[0][0][0][1])(quad_verts[0][0][0][2]);
            d(1) = _grid_distance[quad_verts[0][2][0][0]](quad_verts[0][2][0][1])(quad_verts[0][2][0][2]);
            d(2) = _grid_distance[quad_verts[2][2][0][0]](quad_verts[2][2][0][1])(quad_verts[2][2][0][2]);
            d(3) = _grid_distance[quad_verts[2][2][2][0]](quad_verts[2][2][2][1])(quad_verts[2][2][2][2]);
            d(4) = _grid_distance[quad_verts[0][1][0][0]](quad_verts[0][1][0][1])(quad_verts[0][1][0][2]);
            d(5) = _grid_distance[quad_verts[1][2][0][0]](quad_verts[1][2][0][1])(quad_verts[1][2][0][2]);
            d(6) = _grid_distance[quad_verts[2][2][1][0]](quad_verts[2][2][1][1])(quad_verts[2][2][1][2]);
            d(7) = _grid_distance[quad_verts[1][1][0][0]](quad_verts[1][1][0][1])(quad_verts[1][1][0][2]);
            d(8) = _grid_distance[quad_verts[1][2][1][0]](quad_verts[1][2][1][1])(quad_verts[1][2][1][2]);
            d(9) = _grid_distance[quad_verts[1][1][1][0]](quad_verts[1][1][1][1])(quad_verts[1][1][1][2]); */           

            d(0) = _grid_distance[quad_verts[0][0][0][0]](quad_verts[0][0][0][2])(quad_verts[0][0][0][1]);
            d(1) = _grid_distance[quad_verts[0][2][0][0]](quad_verts[0][2][0][2])(quad_verts[0][2][0][1]);
            d(2) = _grid_distance[quad_verts[2][2][0][0]](quad_verts[2][2][0][2])(quad_verts[2][2][0][1]);
            d(3) = _grid_distance[quad_verts[2][2][2][0]](quad_verts[2][2][2][2])(quad_verts[2][2][2][1]);
            d(4) = _grid_distance[quad_verts[0][1][0][0]](quad_verts[0][1][0][2])(quad_verts[0][1][0][1]);
            d(5) = _grid_distance[quad_verts[1][2][0][0]](quad_verts[1][2][0][2])(quad_verts[1][2][0][1]);
            d(6) = _grid_distance[quad_verts[2][2][1][0]](quad_verts[2][2][1][2])(quad_verts[2][2][1][1]);
            d(7) = _grid_distance[quad_verts[1][1][0][0]](quad_verts[1][1][0][2])(quad_verts[1][1][0][1]);
            d(8) = _grid_distance[quad_verts[1][2][1][0]](quad_verts[1][2][1][2])(quad_verts[1][2][1][1]);
            d(9) = _grid_distance[quad_verts[1][1][1][0]](quad_verts[1][1][1][2])(quad_verts[1][1][1][1]);
        }
        else if (tetID == 2) {//TET0746 - 0476
            order[0] = 1; order[1] = 2; order[2] = 0;
            //order[0] = 0; order[1] = 1; order[2] = 2;
            /*d(0) = _grid_distance[quad_verts[0][0][0][0]](quad_verts[0][0][0][1])(quad_verts[0][0][0][2]);
            d(1) = _grid_distance[quad_verts[0][2][0][0]](quad_verts[0][2][0][1])(quad_verts[0][2][0][2]);
            d(2) = _grid_distance[quad_verts[0][2][2][0]](quad_verts[0][2][2][1])(quad_verts[0][2][2][2]);
            d(3) = _grid_distance[quad_verts[2][2][2][0]](quad_verts[2][2][2][1])(quad_verts[2][2][2][2]);
            d(4) = _grid_distance[quad_verts[0][1][0][0]](quad_verts[0][1][0][1])(quad_verts[0][1][0][2]);
            d(5) = _grid_distance[quad_verts[0][2][1][0]](quad_verts[0][2][1][1])(quad_verts[0][2][1][2]);
            d(6) = _grid_distance[quad_verts[1][2][2][0]](quad_verts[1][2][2][1])(quad_verts[1][2][2][2]);
            d(7) = _grid_distance[quad_verts[0][1][1][0]](quad_verts[0][1][1][1])(quad_verts[0][1][1][2]);
            d(8) = _grid_distance[quad_verts[1][2][1][0]](quad_verts[1][2][1][1])(quad_verts[1][2][1][2]);
            d(9) = _grid_distance[quad_verts[1][1][1][0]](quad_verts[1][1][1][1])(quad_verts[1][1][1][2]);*/

            d(0) = _grid_distance[quad_verts[0][0][0][0]](quad_verts[0][0][0][2])(quad_verts[0][0][0][1]);
            d(1) = _grid_distance[quad_verts[0][2][0][0]](quad_verts[0][2][0][2])(quad_verts[0][2][0][1]);
            d(2) = _grid_distance[quad_verts[0][2][2][0]](quad_verts[0][2][2][2])(quad_verts[0][2][2][1]);
            d(3) = _grid_distance[quad_verts[2][2][2][0]](quad_verts[2][2][2][2])(quad_verts[2][2][2][1]);
            d(4) = _grid_distance[quad_verts[0][1][0][0]](quad_verts[0][1][0][2])(quad_verts[0][1][0][1]);
            d(5) = _grid_distance[quad_verts[0][2][1][0]](quad_verts[0][2][1][2])(quad_verts[0][2][1][1]);
            d(6) = _grid_distance[quad_verts[1][2][2][0]](quad_verts[1][2][2][2])(quad_verts[1][2][2][1]);
            d(7) = _grid_distance[quad_verts[0][1][1][0]](quad_verts[0][1][1][2])(quad_verts[0][1][1][1]);
            d(8) = _grid_distance[quad_verts[1][2][1][0]](quad_verts[1][2][1][2])(quad_verts[1][2][1][1]);
            d(9) = _grid_distance[quad_verts[1][1][1][0]](quad_verts[1][1][1][2])(quad_verts[1][1][1][1]);
        }
        else if (tetID == 3) {//TET0126
            order[0] = 0; order[1] = 2; order[2] = 1;
            //order[0] = 0; order[1] = 1; order[2] = 2;
            /*d(0) = _grid_distance[quad_verts[0][0][0][0]](quad_verts[0][0][0][1])(quad_verts[0][0][0][2]);
            d(1) = _grid_distance[quad_verts[2][0][0][0]](quad_verts[2][0][0][1])(quad_verts[2][0][0][2]);
            d(2) = _grid_distance[quad_verts[2][0][2][0]](quad_verts[2][0][2][1])(quad_verts[2][0][2][2]);
            d(3) = _grid_distance[quad_verts[2][2][2][0]](quad_verts[2][2][2][1])(quad_verts[2][2][2][2]);
            d(4) = _grid_distance[quad_verts[1][0][0][0]](quad_verts[1][0][0][1])(quad_verts[1][0][0][2]);
            d(5) = _grid_distance[quad_verts[2][0][1][0]](quad_verts[2][0][1][1])(quad_verts[2][0][1][2]);
            d(6) = _grid_distance[quad_verts[2][1][2][0]](quad_verts[2][1][2][1])(quad_verts[2][1][2][2]);
            d(7) = _grid_distance[quad_verts[1][0][1][0]](quad_verts[1][0][1][1])(quad_verts[1][0][1][2]);
            d(8) = _grid_distance[quad_verts[2][1][1][0]](quad_verts[2][1][1][1])(quad_verts[2][1][1][2]);
            d(9) = _grid_distance[quad_verts[1][1][1][0]](quad_verts[1][1][1][1])(quad_verts[1][1][1][2]);*/

            d(0) = _grid_distance[quad_verts[0][0][0][0]](quad_verts[0][0][0][2])(quad_verts[0][0][0][1]);
            d(1) = _grid_distance[quad_verts[2][0][0][0]](quad_verts[2][0][0][2])(quad_verts[2][0][0][1]);
            d(2) = _grid_distance[quad_verts[2][0][2][0]](quad_verts[2][0][2][2])(quad_verts[2][0][2][1]);
            d(3) = _grid_distance[quad_verts[2][2][2][0]](quad_verts[2][2][2][2])(quad_verts[2][2][2][1]);
            d(4) = _grid_distance[quad_verts[1][0][0][0]](quad_verts[1][0][0][2])(quad_verts[1][0][0][1]);
            d(5) = _grid_distance[quad_verts[2][0][1][0]](quad_verts[2][0][1][2])(quad_verts[2][0][1][1]);
            d(6) = _grid_distance[quad_verts[2][1][2][0]](quad_verts[2][1][2][2])(quad_verts[2][1][2][1]);
            d(7) = _grid_distance[quad_verts[1][0][1][0]](quad_verts[1][0][1][2])(quad_verts[1][0][1][1]);
            d(8) = _grid_distance[quad_verts[2][1][1][0]](quad_verts[2][1][1][2])(quad_verts[2][1][1][1]);
            d(9) = _grid_distance[quad_verts[1][1][1][0]](quad_verts[1][1][1][2])(quad_verts[1][1][1][1]);
        }
        else if (tetID == 4) {//TET0236 - 0326
            order[0] = 2; order[1] = 0; order[2] = 1;
            //order[0] = 0; order[1] = 1; order[2] = 2;
            /*
            d(0) = _grid_distance[quad_verts[0][0][0][0]](quad_verts[0][0][0][1])(quad_verts[0][0][0][2]);
            d(1) = _grid_distance[quad_verts[0][0][2][0]](quad_verts[0][0][2][1])(quad_verts[0][0][2][2]);
            d(2) = _grid_distance[quad_verts[2][0][2][0]](quad_verts[2][0][2][1])(quad_verts[2][0][2][2]);
            d(3) = _grid_distance[quad_verts[2][2][2][0]](quad_verts[2][2][2][1])(quad_verts[2][2][2][2]);
            d(4) = _grid_distance[quad_verts[0][0][1][0]](quad_verts[0][0][1][1])(quad_verts[0][0][1][2]);
            d(5) = _grid_distance[quad_verts[1][0][2][0]](quad_verts[1][0][2][1])(quad_verts[1][0][2][2]);
            d(6) = _grid_distance[quad_verts[2][1][2][0]](quad_verts[2][1][2][1])(quad_verts[2][1][2][2]);
            d(7) = _grid_distance[quad_verts[1][0][1][0]](quad_verts[1][0][1][1])(quad_verts[1][0][1][2]);
            d(8) = _grid_distance[quad_verts[1][1][2][0]](quad_verts[1][1][2][1])(quad_verts[1][1][2][2]);
            d(9) = _grid_distance[quad_verts[1][1][1][0]](quad_verts[1][1][1][1])(quad_verts[1][1][1][2]);
            */
            d(0) = _grid_distance[quad_verts[0][0][0][0]](quad_verts[0][0][0][2])(quad_verts[0][0][0][1]);
            d(1) = _grid_distance[quad_verts[0][0][2][0]](quad_verts[0][0][2][2])(quad_verts[0][0][2][1]);
            d(2) = _grid_distance[quad_verts[2][0][2][0]](quad_verts[2][0][2][2])(quad_verts[2][0][2][1]);
            d(3) = _grid_distance[quad_verts[2][2][2][0]](quad_verts[2][2][2][2])(quad_verts[2][2][2][1]);
            d(4) = _grid_distance[quad_verts[0][0][1][0]](quad_verts[0][0][1][2])(quad_verts[0][0][1][1]);
            d(5) = _grid_distance[quad_verts[1][0][2][0]](quad_verts[1][0][2][2])(quad_verts[1][0][2][1]);
            d(6) = _grid_distance[quad_verts[2][1][2][0]](quad_verts[2][1][2][2])(quad_verts[2][1][2][1]);
            d(7) = _grid_distance[quad_verts[1][0][1][0]](quad_verts[1][0][1][2])(quad_verts[1][0][1][1]);
            d(8) = _grid_distance[quad_verts[1][1][2][0]](quad_verts[1][1][2][2])(quad_verts[1][1][2][1]);
            d(9) = _grid_distance[quad_verts[1][1][1][0]](quad_verts[1][1][1][2])(quad_verts[1][1][1][1]);
        }
        else if (tetID == 5) {//TET0376
            order[0] = 2; order[1] = 1; order[2] = 0;
            //order[0] = 0; order[1] = 1; order[2] = 2;
            /*d(0) = _grid_distance[quad_verts[0][0][0][0]](quad_verts[0][0][0][1])(quad_verts[0][0][0][2]);
            d(1) = _grid_distance[quad_verts[0][0][2][0]](quad_verts[0][0][2][1])(quad_verts[0][0][2][2]);
            d(2) = _grid_distance[quad_verts[0][2][2][0]](quad_verts[0][2][2][1])(quad_verts[0][2][2][2]);
            d(3) = _grid_distance[quad_verts[2][2][2][0]](quad_verts[2][2][2][1])(quad_verts[2][2][2][2]);
            d(4) = _grid_distance[quad_verts[0][0][1][0]](quad_verts[0][0][1][1])(quad_verts[0][0][1][2]);
            d(5) = _grid_distance[quad_verts[0][1][2][0]](quad_verts[0][1][2][1])(quad_verts[0][1][2][2]);
            d(6) = _grid_distance[quad_verts[1][2][2][0]](quad_verts[1][2][2][1])(quad_verts[1][2][2][2]);
            d(7) = _grid_distance[quad_verts[0][1][1][0]](quad_verts[0][1][1][1])(quad_verts[0][1][1][2]);
            d(8) = _grid_distance[quad_verts[1][1][2][0]](quad_verts[1][1][2][1])(quad_verts[1][1][2][2]);
            d(9) = _grid_distance[quad_verts[1][1][1][0]](quad_verts[1][1][1][1])(quad_verts[1][1][1][2]);
            */

            d(0) = _grid_distance[quad_verts[0][0][0][0]](quad_verts[0][0][0][2])(quad_verts[0][0][0][1]);
            d(1) = _grid_distance[quad_verts[0][0][2][0]](quad_verts[0][0][2][2])(quad_verts[0][0][2][1]);
            d(2) = _grid_distance[quad_verts[0][2][2][0]](quad_verts[0][2][2][2])(quad_verts[0][2][2][1]);
            d(3) = _grid_distance[quad_verts[2][2][2][0]](quad_verts[2][2][2][2])(quad_verts[2][2][2][1]);
            d(4) = _grid_distance[quad_verts[0][0][1][0]](quad_verts[0][0][1][2])(quad_verts[0][0][1][1]);
            d(5) = _grid_distance[quad_verts[0][1][2][0]](quad_verts[0][1][2][2])(quad_verts[0][1][2][1]);
            d(6) = _grid_distance[quad_verts[1][2][2][0]](quad_verts[1][2][2][2])(quad_verts[1][2][2][1]);
            d(7) = _grid_distance[quad_verts[0][1][1][0]](quad_verts[0][1][1][2])(quad_verts[0][1][1][1]);
            d(8) = _grid_distance[quad_verts[1][1][2][0]](quad_verts[1][1][2][2])(quad_verts[1][1][2][1]);
            d(9) = _grid_distance[quad_verts[1][1][1][0]](quad_verts[1][1][1][2])(quad_verts[1][1][1][1]);
        }

        return d;
    }

    SimTK::Vector MeshDistanceGrid::computeCoefficents(SimTK::Vector d, Array<int> order) const {
        SimTK::Vector a(10);

        int xi =  order[0];
        int yi =  order[1];
        int zi =  order[2];

        a(xi) = 2 * d(0) + 2 * d(1) - 4 * d(4);
        a(yi) = 2 * d(1) + 2 * d(2) - 4 * d(5);
        a(zi) = 2 * d(2) + 2 * d(3) - 4 * d(6);

        a(3 + xi) = -4 * d(2) + 4 * d(5) + 4 * d(6) - 4 * d(8);
        a(3 + yi) = -4 * d(5) + 4 * d(7) + 4 * d(8) - 4 * d(9);
        a(3 + zi) = -4 * d(1) + 4 * d(4) + 4 * d(5) - 4 * d(7);

        a(6 + xi) = -3 * d(0) - d(1) + 4 * d(4);
        a(6 + yi) = d(1) - d(2) - 4 * d(4) + 4 * d(7);
        a(6 + zi) = d(2) - d(3) - 4 * d(7) + 4 * d(9);

        a(9) = d(0);

        return a;
    }

    int MeshDistanceGrid::roundUpToEven(double num) const {
        int roundedUp = static_cast<int>(std::ceil(num));
        // If the rounded-up value is odd, add 1 to make it even
        if (roundedUp % 2 != 0) {
            roundedUp++;
        }
        return roundedUp;
    }

    SimTK::Vec3 MeshDistanceGrid::getVertexPoint(Array<int> vert_ind) const {

        return _grid_points[vert_ind[0]][vert_ind[1]][vert_ind[2]];

    }
    
    double MeshDistanceGrid::getVertexSignedDistance(Array<int> vert_ind) const {
        return _grid_distance[vert_ind[0]][vert_ind[1]][vert_ind[2]];
    }

    SimTK::Vec3 MeshDistanceGrid::findNearestSurfacePoint(SimTK::Vec3 aPoint, double tolerance) const {
        int max_iterations = 500;
        SimTK::Vec3 step_point = aPoint;

        int i = 0;
        for (i = 0; i < max_iterations; ++i){
            double distance = calcSignedDistance(step_point);
            SimTK::UnitVec3 normal = calcNormal(step_point);
            
            if (distance < tolerance) { break; }

            step_point = step_point + distance * normal;
        }

        if (i == max_iterations) {
            OPENSIM_THROW(Exception, "max iterations exceeded");
        }

        return step_point;
    }

    /*
    bool MeshDistanceGrid::intersectsRayGrid(SimTK::Vec3 origin, SimTK::UnitVec3 direction, double& distance) const {
        

        SimTK::Vec3 box_origin = _grid_origin;       // Set this to the minimum corner of the AABB
        SimTK::Vec3 box_dimensions = _grid_dimensions;   // Set this to the dimensions of the box (widths along each axis)

        SimTK::Vec3 invDir(1.0 / direction[0], 1.0 / direction[1], 1.0 / direction[2]);
        SimTK::Vec3 box_max = box_origin + box_dimensions;

        SimTK::Vec3 t1 = (box_origin - origin).elementwiseMultiply(invDir);
        SimTK::Vec3 t2 = (box_max - origin).elementwiseMultiply(invDir);

        SimTK::Vec3 tminVec, tmaxVec;
        for (int i = 0; i < 3; ++i) {
            tminVec[i] = std::min(t1[i], t2[i]);
            tmaxVec[i] = std::max(t1[i], t2[i]);
        }


        double tmin = std::max({ tminVec[0], tminVec[1], tminVec[2], 0.0 });
        double tmax = std::min({ tmaxVec[0], tmaxVec[1], tmaxVec[2], distance });

        return tmin <= tmax;
    
    }*/

    bool MeshDistanceGrid::intersectsRayGrid(SimTK::Vec3 origin, SimTK::UnitVec3 direction, double& distance) const {
        SimTK::Vec3 box_origin = _grid_origin;       // Set this to the minimum corner of the AABB
        SimTK::Vec3 box_dimensions = _grid_dimensions;   // Set this to the dimensions of the box (widths along each axis)

        SimTK::Vec3 invDir(1.0 / direction[0], 1.0 / direction[1], 1.0 / direction[2]);
        SimTK::Vec3 box_max = box_origin + box_dimensions;

        SimTK::Vec3 t1 = (box_origin - origin).elementwiseMultiply(invDir);
        SimTK::Vec3 t2 = (box_max - origin).elementwiseMultiply(invDir);

        SimTK::Vec3 tminVec(std::min(t1[0], t2[0]),
            std::min(t1[1], t2[1]),
            std::min(t1[2], t2[2]));

        SimTK::Vec3 tmaxVec(std::max(t1[0], t2[0]),
            std::max(t1[1], t2[1]),
            std::max(t1[2], t2[2]));

        double tmin = std::max({ tminVec[0], tminVec[1], tminVec[2] });
        double tmax = std::min({ tmaxVec[0], tmaxVec[1], tmaxVec[2] });

        if (tmax < 0.0 || tmin > tmax || tmin > distance)
            return false;

        distance = std::max(tmin, 0.0);  // Clamp to zero if inside box
        return true;
    }

    bool MeshDistanceGrid::intersectsRay(SimTK::Vec3 origin, SimTK::UnitVec3 direction, double& distance) const {

        double tolerance = 1e-9;

        if (intersectsRayGrid(origin, direction, distance)==false) {
            return false;
        }

        int inside_sign = 1;
        if (calcSignedDistance(origin) > 0) { inside_sign = -1; }


        int max_iterations = 500;
        int i = 0;




        SimTK::Vec3 iter_point = origin;

        for (i = 0; i < max_iterations; ++i) {
            double step_distance = calcSignedDistance(iter_point);
            step_distance = step_distance * inside_sign;
            if (step_distance < tolerance) {
                break;
            }
            iter_point = iter_point + step_distance * direction;
        }


        if (i == max_iterations) {
            distance = -1;
            return false;
        }

        distance = (origin - iter_point).norm();
        return true;
    }

} // namespace OpenSim