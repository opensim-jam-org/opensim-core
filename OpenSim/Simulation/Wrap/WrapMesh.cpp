#include "WrapMesh.h"
#include "PathWrap.h"
#include "WrapResult.h"
#include <OpenSim/Common/IO.h>
#include "OpenSim/Simulation/Model/Model.h"

#include "WrapMath.h"
#include <OpenSim/Common/SimmMacros.h>
#include <OpenSim/Common/ModelDisplayHints.h>
#include <OpenSim/Common/ScaleSet.h>

//#include <SimTKcommon.h>
//#include <vector>

using SimTK::Vec3;

namespace OpenSim {

    // Default constructor
     /** The default constructor serves no purpose other than satisfying a
    compiler demand. */

    WrapMesh::WrapMesh() : _triangleMesh(initPolyMesh()) {
        constructProperties();
        _mesh_cached = false;
        if (!get_mesh_file().empty()) {
            loadMesh(get_mesh_file());
        }
    }

    // Constructor with mesh file
    WrapMesh::WrapMesh(const std::string& meshFilePath) : _triangleMesh(loadPolyMesh(meshFilePath)){
        constructProperties();
        set_mesh_file(meshFilePath);
        
        SimTK::PolygonalMesh mesh;
        std::string final_meshFilePath = findMeshFile(meshFilePath);
        //mesh.loadFile(final_meshFilePath);

        //_mesh_grid.set_grid_pad(SimTK::Vec3(0.2));
        //_mesh_grid.setMesh(mesh);

        //_mesh_cached = true;
        loadMesh(meshFilePath);
    }

    // Destructor.

   // WrapMesh::~WrapMesh()
    //{
    //}

    SimTK::PolygonalMesh WrapMesh::loadPolyMesh(const std::string& meshFilePath) {
        SimTK::PolygonalMesh mesh;

        std::string final_meshFilePath = findMeshFile(meshFilePath);

        mesh.loadFile(final_meshFilePath);
        return mesh;
    }

    SimTK::PolygonalMesh WrapMesh::initPolyMesh() {
        SimTK::PolygonalMesh mesh;

        // Define vertices
        int v0 = mesh.addVertex(SimTK::Vec3(0, 0, 0));
        int v1 = mesh.addVertex(SimTK::Vec3(1, 0, 0));
        int v2 = mesh.addVertex(SimTK::Vec3(0, 1, 0));
        int v3 = mesh.addVertex(SimTK::Vec3(0, 0, 1));
    
        
        SimTK::Array_<int> face0(3);
        face0[0] = v0;
        face0[1] = v2;
        face0[2] = v1;
        mesh.addFace( face0);

        SimTK::Array_<int> face1(3);
        face1[0] = v0;
        face1[1] = v1;
        face1[2] = v3;
        mesh.addFace(face1);

        SimTK::Array_<int> face2(3);
        face2[0] = v0;
        face2[1] = v3;
        face2[2] = v2;
        mesh.addFace(face2);

        SimTK::Array_<int> face3(3);
        face3[0] = v1;
        face3[1] = v2;
        face3[2] = v3;
        mesh.addFace(face3);
        
        return mesh;
    }
    
    // Define constructProperties
    void WrapMesh::constructProperties() {
        constructProperty_mesh_file("");
        constructProperty_num_knots(20);
        constructProperty_wrap_stiffness(1.0);
        constructProperty_contact_stiffness(10.0);
        constructProperty_length_tolerance(1e-8);
        constructProperty_max_iterations(20);
        constructProperty_damping(10.0);
        constructProperty_hessian_step(1e-8);
        constructProperty_max_knot_displacement(1e-3);
    }

    void WrapMesh::extendFinalizeFromProperties()
    {
        // Base class
        Super::extendFinalizeFromProperties();

        // maybe set a parent pointer, _body = aBody;
        OPENSIM_THROW_IF_FRMOBJ(
            get_mesh_file().empty(),
            InvalidPropertyValue,
            getProperty_mesh_file().getName(),
            "mesh file must be defined.");

        loadMesh(get_mesh_file());     
    }

    std::string WrapMesh::getDimensionsString() const
    {
        std::stringstream dimensions;
        dimensions << "meters";

        return dimensions.str();
    }

    
    // Load mesh from file
    void WrapMesh::loadMesh(const std::string& meshFilePath) {
        if (!_mesh_cached){
            SimTK::PolygonalMesh mesh;

            std::string final_meshFilePath = findMeshFile(meshFilePath);

            mesh.loadFile(final_meshFilePath);
            _triangleMesh = SimTK::ContactGeometry::TriangleMesh(mesh,true);

            _mesh_grid.set_grid_pad(SimTK::Vec3(0.05));

            _mesh_grid.set_resolution(0, 60);
            _mesh_grid.set_resolution(1, 60);
            _mesh_grid.set_resolution(2, 60);
            
            _mesh_grid.setMesh(mesh);
            
            

            _mesh_cached = true;
        }
    }
    
    std::string WrapMesh::findMeshFile(const std::string& file) 
    {
        /*This is a modified version of the code found in Geometry.cpp
        Mesh::extendFinalizeFromProperties to find geometry files in
        the same directory as the modelDir, modelDir/Geometry, or
        the installDir: OPENSIM_HOME/Geometry

        It plays some games to figure out the modelDir, because the
        Smith2018ContactMesh can't call getModel() at this stage
        */

        // File is a .vtp, .stl, or .obj; attempt to find it.
        const Component* rootModel = nullptr;
        if (!hasOwner()) {
            log_warn("WrapMesh {} not connected to a model.",
                getName());

            return file;   // Orphan Mesh not part of a model
        }
        const Component* owner = &getOwner();
        while (owner != nullptr) {
            if (dynamic_cast<const Model*>(owner) != nullptr) {
                rootModel = owner;
                break;
            }
            if (owner->hasOwner())
                owner = &(owner->getOwner()); // traverse up Component tree
            else
                break; // can't traverse up.
        }

        if (rootModel == nullptr) {
            log_warn("WrapMesh {} not connected to a model",
                getName());

            return file;   // Orphan Mesh not descendant of a model
        }

        // Current interface to Visualizer calls generateDecorations on every
        // frame. On first time through, load file and create DecorativeMeshFile
        // and cache it so we don't load files from disk during live rendering.
        //const std::string& file = get_mesh_file();
        if (file.empty() || file.compare(PropertyStr::getDefaultStr()) == 0) {
            log_error("No mesh_file property defined in Smith2018ContactMesh: "
                "{}", getName());
            OPENSIM_THROW(Exception, "");
            //return;  // Return immediately if no file has been specified.
        }

        bool isAbsolutePath; std::string directory, fileName, extension;
        SimTK::Pathname::deconstructPathname(file,
            isAbsolutePath, directory, fileName, extension);
        const std::string lowerExtension = SimTK::String::toLower(extension);
        if (lowerExtension != ".vtp" && lowerExtension != ".obj" && lowerExtension != ".stl") {
            log_error("WrapMesh file type error: '{}'; "
                "only .vtp, .stl, and .obj files currently supported.",
                file);
            OPENSIM_THROW(Exception, "");
            //return;
        }

        SimTK::Array_<std::string> attempts;
        const Model& model = dynamic_cast<const Model&>(*rootModel);
        bool foundIt = ModelVisualizer::findGeometryFile(model, file, isAbsolutePath, attempts);

        if (!foundIt) {

            log_error("Couldn't find file '{}'.", file);

            log_error("The following locations were tried:");
            for (unsigned i = 0; i < attempts.size(); ++i)
                log_error(attempts[i]);

            if (!isAbsolutePath &&
                !SimTK::Pathname::environmentVariableExists("OPENSIM_HOME"))
                log_debug("Set environment variable OPENSIM_HOME to search $OPENSIM_HOME/Geometry.");
            OPENSIM_THROW(Exception, "");
            //return;
        }

        try {
            std::ifstream objFile;
            objFile.open(attempts.back().c_str());
            // objFile closes when destructed
            // if the file can be opened but had bad contents e.g. binary vtp 
            // it will be handled downstream 
        }
        catch (const std::exception& e) {
            log_warn("Visualizer couldn't open {} because: {}",
                attempts.back(), e.what());
            OPENSIM_THROW(Exception, "");
            //return;
        }

        return attempts.back();
    }

    // Override lineWrap method
    int WrapMesh::wrapLine(const SimTK::State& s, SimTK::Vec3& aPoint1, SimTK::Vec3& aPoint2,
        const PathWrap& aPathWrap, WrapResult& aWrapResult, bool& aFlag) const {

        /*
        Array<int> vert_ind(0, 3, 3);
        for (int x = 0; x < 5; ++x) {
            for (int y = 0; y < 5; ++y) {
                for (int z = 0; z < 5; ++z) {
                    vert_ind[0] = x;
                    vert_ind[1] = y;
                    vert_ind[2] = z;

                    std::cout << _mesh_grid.getVertexSignedDistance(vert_ind) << std::endl;
                }
            }
        }
        */
    

        //noWrap,          // the path segment did not intersect the wrap object
        //insideRadius,    // one or both path points are inside the wrap object
        //wrapped,         // successful wrap, but may not be 'best' path
        //mandatoryWrap    // successful wrap that must be used (e.g., both tangent
              // points are on the constrained side of the wrap object)
        
        aFlag = true;

        aWrapResult.wrap_pts.setSize(0);
        aWrapResult.wrap_path_length = 0.0;

        //copy previous wrap results

        const WrapResult& previousWrap = aPathWrap.getPreviousWrap();
        aWrapResult.factor = previousWrap.factor;
        for (int i = 0; i < 3; i++)
        {
            aWrapResult.r1[i] =  previousWrap.r1[i] * previousWrap.factor;
            aWrapResult.r2[i] =  previousWrap.r2[i] * previousWrap.factor;
            aWrapResult.c1[i] = previousWrap.c1[i];
            aWrapResult.sv[i] =  previousWrap.sv[i];
        }

        aWrapResult.factor = 1.0;

        

        //aWrapResult.wrap_pts.append(Vec3(0));
        //aWrapResult.wrap_path_length = 1.0;
        
        //return mandatoryWrap;
        
        if (aPoint1.isNaN()) {
            std::cout << "aPoint1 Nan" << previousWrap.r1 << " " << previousWrap.r2 <<std::endl;
            aFlag = false;
            return noWrap;
        }
        if (aPoint2.isNaN()) {
            std::cout << "aPoint2 Nan" << std::endl;
            aFlag = false;
            return noWrap;
        }

        if (aPoint1(0) > 1e10) {
            std::cout << "aPoint1 Inf" << previousWrap.r1 << " " << previousWrap.r2 << std::endl;
            aFlag = false;
            return noWrap;
        }
        if (aPoint2(0) > 1e10) {
            std::cout << "aPoint2 Inf" << previousWrap.r1 << " " << previousWrap.r2 << std::endl;
            aFlag = false;
            return noWrap;
        }

        // Check for noWrap
        SimTK::UnitVec3 dir_vec((aPoint2 - aPoint1).normalize());
        //std::cout << aPoint1 << "\t" << aPoint2 << "\t" << dir_vec << "\t" << _triangleMesh.getNumFaces() <<std::endl;

        double distance;
        SimTK::UnitVec3 normal;
        //bool hit1 = _triangleMesh.intersectsRay(aPoint1, dir_vec, distance, normal);
        bool hit1 = _mesh_grid.intersectsRay(aPoint1, dir_vec, distance);
        if (hit1 == false) {
            aFlag = false;
            return noWrap;
        }
        //distance = 1;
        if (distance > (aPoint2 - aPoint1).norm()) {
            aFlag = false;
            return noWrap;
        }

        // Check for inside
       /* bool P1isInside = false;
        _triangleMesh.findNearestPoint(aPoint1, P1isInside, normal);
        bool P2isInside = false;
        _triangleMesh.findNearestPoint(aPoint2, P2isInside, normal);

        if (P1isInside || P2isInside) {
            aFlag = true;
            return insideRadius;
        }*/

        if (_mesh_grid.calcSignedDistance(aPoint1) < 0) { 
            aFlag = true; 
            return insideRadius; }

        if (_mesh_grid.calcSignedDistance(aPoint2) < 0) { 
            aFlag = true; 
            return insideRadius; }



        //Find Wrap Path
        const double wrapStiffness = get_wrap_stiffness();
        const double contactStiffness = get_contact_stiffness();
        const double tolerance = get_length_tolerance();
        const int maxIterations = get_max_iterations();
        //const double wrapOffset = 1e-8;
        const int numKnots = get_num_knots();
        const double damping = get_damping() / (numKnots * numKnots);
        const double hessian_step = get_hessian_step();

        // Build Wrap Stiffness Matrix
        SimTK::Mat33 K_wrap_mat(0.0);
        K_wrap_mat(0, 0) = 2 * wrapStiffness;
        K_wrap_mat(1, 1) = 2 * wrapStiffness;
        K_wrap_mat(2, 2) = 2 * wrapStiffness;

        SimTK::Vector_<Vec3> D_3d_mat(numKnots);

        SimTK::Vector_<SimTK::Mat33> B_3d_mat(numKnots);
        SimTK::Vector_<SimTK::Mat33> A_3d_mat(numKnots - 1);
        SimTK::Vector_<SimTK::Mat33> C_3d_mat(numKnots - 1);

        SimTK::Mat33 A_mat(1.0);
        SimTK::Mat33 C_mat(1.0);

        A_mat = A_mat * -wrapStiffness;
        C_mat = C_mat * -wrapStiffness;

        for (int k = 0; k < numKnots - 1; ++k) {
            A_3d_mat(k) = A_mat;
            C_3d_mat(k) = C_mat;
        }

        SimTK::Vector_<Vec3> knotPositions(numKnots, Vec3(0));

        //SimTK::Vec3 frame_origin = getFrame().expressVectorInGround(s, SimTK::Vec3(0));
        //SimTK::Vec3 frame_displace = frame_origin - previousWrap.frame_origin;
        //aWrapResult.frame_origin = frame_origin;

        //const WrapResult& previousWrap = aPathWrap.getPreviousWrap();
        if (previousWrap.knot_pts.getSize() == 0) {
            initializeKnots(aPoint1, aPoint2, knotPositions);
        }
        else {
            for (int k = 0; k < numKnots - 1; ++k) {
                knotPositions[k] = previousWrap.knot_pts[k];
            }
        }

       
        initializeKnots(aPoint1, aPoint2, knotPositions);



        SimTK::Vector_<Vec3> knotDisplacements(numKnots, Vec3(0));

        SimTK::Array_<bool> knotContact(numKnots, false);

        // Iteratively compute equilibrium knot positions
        double previousLength = computePathLength(aPoint1, aPoint2, knotPositions);
        double currentLength = 0.0;
        double length_change = 0.0;

        int count = 0;
        for (int iter = 0; iter < maxIterations; ++iter) {
            count++;
            
            //std::cout << "Iteration: " << iter << std::endl;
            for (int k = 0; k < numKnots; ++k) {
                knotContact[k] =false;
                // Wrap
                Vec3 forward_knot_pos;
                Vec3 backward_knot_pos;

                if (k == numKnots - 1) { forward_knot_pos = aPoint2; }
                else { forward_knot_pos = knotPositions[k + 1]; }

                if (k == 0) { backward_knot_pos = aPoint1; }
                else { backward_knot_pos = knotPositions[k - 1]; }

                Vec3 F_wrap = wrapStiffness * (forward_knot_pos - 2 * knotPositions[k] + backward_knot_pos);

                //std::cout << k << '\t' << (forward_knot_pos - 2 * knotPositions[k] + backward_knot_pos)<< std::endl;

                // Contact
                bool inside = false;
                //SimTK::UnitVec3 surface_normal;
                double distance = 0.0;

                //std::cout << k << '\t' << knotPositions[k] << '\t' << knotPositions.size()  << std::endl;
                /*
                SimTK::UnitVec3 knot_normal(0);
                SimTK::Vec3 surface_point = _triangleMesh.findNearestPoint(knotPositions[k], inside, knot_normal);
                //std::cout << knot_normal << std::endl;

                //SimTK::Vec3 knot_normal(0);

                if (inside) {
                    SimTK::Vec3 knot_vec = surface_point - knotPositions[k];
                    distance = -knot_vec.norm();
                    //knot_normal = knot_normal.normalize();
                }
                */

                
                distance = _mesh_grid.calcSignedDistance(knotPositions[k]);
                //std::cout << "knot dist: " << distance << std::endl;
                if (distance <= 0) {
                    inside = true;
                }

                SimTK::UnitVec3 knot_normal = _mesh_grid.calcNormal(knotPositions[k]);

                Vec3 F_contact(0);
                SimTK::Mat33 K_cnt_mat(0.0);

                if (inside) {
                    knotContact[k] = true;

                    F_contact = -contactStiffness * distance * knot_normal;
                    // K_cnt_mat = SimTK::Mat33(-10.0);

                     //Compute Hessian Matrix
                     SimTK::Mat33 hessian_mat = _mesh_grid.calcHessian(knotPositions[k]);
                     //std::cout << hessian_mat << std::endl;
                     K_cnt_mat = (contactStiffness + damping) * SimTK::outer(knot_normal, knot_normal) +contactStiffness * distance * hessian_mat;
                    //std::cout << distance << "\t" << knot_normal << std::endl;
                }
                else {
                    knotContact[k] = false;
                }


                // Assemble Matrices
                Vec3 F_total = F_wrap + F_contact;

                // std::cout << k << '\t' << F_wrap << '\t' << F_contact << std::endl;

                D_3d_mat[k] = F_total;

                //std::cout << k << '\t' << K_wrap_mat << '\t' << K_cnt_mat << std::endl;

                SimTK::Mat33 B_mat = K_wrap_mat + K_cnt_mat;

                B_3d_mat[k] = B_mat;


                //SimTK::Matrix blockTridiagonalK = computeStiffnessMatrix(knotPositions, stiffness, contactStiffness);
                //SimTK::Vector_<Vec3> forces = computeForces(knotPositions, stiffness, contactStiffness);
                //SimTK::Vector_<Vec3> displacements = solveBlockTridiagonal(blockTridiagonalK, forces);
            }

            //std::cout << B_3d_mat.size() << std::endl;
            //for (int k = 0; k < B_3d_mat.size(); ++k) {
            //    std::cout << k << '\t' << B_3d_mat[k] << std::endl;}

            knotDisplacements = solveBlockTridiagonal(B_3d_mat, A_3d_mat, C_3d_mat, D_3d_mat);

            double max_displacement = 0.0;
            for (int k = 0; k < numKnots; ++k) {
                if (knotDisplacements[k].norm() > max_displacement) {
                    max_displacement = knotDisplacements[k].norm();
                }
            }
            double max_knot_displacement = 0.001;
            double displacement_scale = 1.0;

            if (max_displacement > get_max_knot_displacement() ){
                displacement_scale = get_max_knot_displacement() / max_displacement;
                //std::cout << "Max_d: " << max_displacement << " " << displacement_scale << std::endl;
            }

            for (int k = 0; k < numKnots; ++k) {
                //std::cout << k << '\t' << knotDisplacements[k] << " d-scale: " << displacement_scale << std::endl;
                knotPositions[k] += knotDisplacements[k] * displacement_scale;
                //std::cout << k << '\t' << knotDisplacements[k] << std::endl;
            }


            // Compute Length and Convergence
            currentLength = computePathLength(aPoint1, aPoint2, knotPositions);
            
            length_change = std::abs(currentLength - previousLength);
            //std::cout << "Length: " << currentLength << "\t" << length_change << std::endl;

            if (length_change < tolerance) {
                break;
            }

            previousLength = currentLength;

            if (count == maxIterations) {
                std::cout << "Maximum number of iterations (" << count << ") exceeded in WrapMesh: " << getName() << " " << length_change << std::endl;
                std::cout << "Max_d: " << max_displacement << " " << displacement_scale << std::endl;
            }
        }

        bool mandoWrap = true;
        if (count == maxIterations) {
            //std::cout << "Maximum number of iterations exceeded in WrapMesh: " << getName() << " " << length_change << std::endl;
            //std::cout << "Max_d: " << max_displacement << " " << displacement_scale << std::endl;
            aFlag = false;
            mandoWrap = false;
        }
        else {
            std::cout << "WrapConverged! Iterations: " << count << std::endl;
           // std::cout << "WrapConverged! Iterations: " << knotContact << std::endl;
        }

        bool noContact = true;

        // Check Final Knot Positions
        for (int k = 0; k < numKnots; ++k) {
            SimTK::Vec3 knot = knotPositions[k];
            if (knot.isNaN()) {
                std::cout << "NaN Knot" << std::endl;
            }
            bool inside = false;
            SimTK::UnitVec3 dummy_normal;
            //_triangleMesh.findNearestPoint(knotPositions[k], knotContact[k], dummy_normal);

            double dist = _mesh_grid.calcSignedDistance(knot);
            if (dist <=0 ){
                knotContact[k] = true;
            //if (knotContact[k]) {
                //aWrapResult.wrap_pts.append(knot);
                noContact = false;
            }
        }

        //std::cout << "Post Cnt" << knotContact << std::endl;

        if (noContact){
            aFlag = false;
            return noWrap;
        }


        bool r1_set = false;
        for (int k = 0; k < numKnots; ++k) {
            if (knotContact[k]) {  
                SimTK::Vec3 back_knot;

                if (k == 0)
                    back_knot = aPoint1;
                else {
                    back_knot = knotPositions(k - 1);
                }

                SimTK::UnitVec3 ray_dir((knotPositions(k) - back_knot).normalize());
                double dist=0;
                //dist = _mesh_grid.calcSignedDistance(knotPositions[k]);
                //if (dist <= 0) {
                //std::cout << ray_dir << "\t " << k << "\t " << back_knot << "\t " << knotPositions(k) << std::endl;
                //if (_triangleMesh.intersectsRay(back_knot, ray_dir, dist, normal)) {
                    //aWrapResult.r1 = knotPositions(k) + ray_dir*dist;
                if(_mesh_grid.intersectsRay(back_knot,ray_dir,dist)){

                    SimTK::Vec3 r1 = back_knot + ray_dir * dist;
                    aWrapResult.r1 = r1;
                    r1_set = true;

                    //bool inside;
                   // SimTK::Vec3 pt_r1 = _mesh_grid.findNearestSurfacePoint(r1);
                    //std::cout << "r1: " << r1 - pt_r1 << std::endl;
                }
                else
                {
                    bool inside = false;
                    SimTK::UnitVec3 normal1;
                   //SimTK::Vec3 test = _mesh_grid.findNearestSurfacePoint(knotPositions[k]);
                    std::cout << "AHHHHHHHH1   " << inside << " " << knotContact[k] << std::endl;
                }
                // bool inside;
                //aWrapResult.r1 = triangleMesh.findNearestPoint(knotPositions[k],inside,normal);
                break;
            }
        }
        
        if (!r1_set) {
            std::cout << "r1 NOT SET " <<  std::endl;
        }


        if (aWrapResult.r1.isNaN()) {
            std::cout << "r1: " << aWrapResult.r1 << std::endl;
        }

        bool r2_isSet = false;
        for (int k = numKnots-1; k >=0 ; --k) {
            if (knotContact[k]) {

                SimTK::Vec3 forward_knot;

                if (k == numKnots - 1)
                    forward_knot = aPoint2;
                else {
                    forward_knot = knotPositions(k + 1);
                }

                //bool inside;
                //aWrapResult.r2 = triangleMesh.findNearestPoint(knotPositions[k], inside, normal);
                SimTK::UnitVec3 ray_dir((forward_knot - knotPositions(k)).normalize());
                double dist = 0;
                //std::cout << ray_dir << "\t " << k << "\t " << knotPositions(k) << "\t " << forward_knot <<std::endl;
                //dist = _mesh_grid.calcSignedDistance(knotPositions[k]);
                //if (dist <= 0){
                //if (_triangleMesh.intersectsRay(knotPositions[k], ray_dir, dist, normal)) {
                if (_mesh_grid.intersectsRay(knotPositions[k], ray_dir, dist)) {
                    SimTK::Vec3 r2 = knotPositions(k) + ray_dir * dist;
                    aWrapResult.r2 = r2;
                    r2_isSet = true;

                    //bool inside;
                    //SimTK::Vec3 pt_r2 = _mesh_grid.findNearestSurfacePoint(r2);
                    //std::cout << "r2: " <<r2 - pt_r2 << std::endl;
                }
                else
                {
                    bool inside = false;
                    SimTK::UnitVec3 normal1;
                    //SimTK::Vec3 test = _triangleMesh.findNearestPoint(knotPositions[k], inside, normal1);
                    std::cout << "AHHHHHHHH2   " <<  inside << " " << knotContact[k] << std::endl;
                }
                break;
            }
        }

        if (!r2_isSet) {
            std::cout << "r2 NOT SET " << std::endl;
        }

        // Populate wrapResult with the computed wrapping path
        //aWrapResult.wrap_path_length = currentLength;
        aWrapResult.wrap_pts.setSize(0);
        aWrapResult.knot_pts.setSize(0);

        aWrapResult.wrap_pts.append(aWrapResult.r1);
        for (int k = 0; k < numKnots; ++k) {
            SimTK::Vec3 knot = knotPositions[k];

            aWrapResult.knot_pts.append(knot);

            if (knotContact[k]) {
                aWrapResult.wrap_pts.append(knot);                
            }
        }
        aWrapResult.wrap_pts.append(aWrapResult.r2);

        for (int i = 0; i < aWrapResult.wrap_pts.getSize()-1; ++i)
        {
            SimTK::Vec3 p = aWrapResult.wrap_pts.get(i);
            SimTK::Vec3 q = aWrapResult.wrap_pts.get(i + 1);
            SimTK::Vec3 dv = q - p;
            aWrapResult.wrap_path_length += dv.norm(); //WrapMath::Magnitude(3, dv);
        }

       
        if (aWrapResult.r2.isNaN()) {
            std::cout << "r2: " << aWrapResult.r2 << std::endl;
        }

        //aWrapResult.wrap_path_length = computePathLength(knotPositions);

        //return mandatoryWrap;
        if (mandoWrap) {
            return mandatoryWrap;
        }
        else {
            return mandatoryWrap;
        }
        
    }

    // Helper methods
    void WrapMesh::initializeKnots(const SimTK::Vec3& pointA, const SimTK::Vec3& pointB,
        SimTK::Vector_<Vec3>& knotPositions) const {
        const int numKnots = knotPositions.size();
        SimTK::Vec3 direction = (pointB - pointA) / (numKnots+1);

        //std::cout << "A: " << pointA << std::endl;
        for (int i = 1; i <= numKnots; ++i) {
            knotPositions[i-1] = pointA + i * direction;
            //std::cout << i-1 << " " << knotPositions[i-1] << std::endl;
        }
        //std::cout << "B: " << pointB << std::endl;
    }

    double WrapMesh::computePathLength(const SimTK::Vec3& aPoint1, const SimTK::Vec3& aPoint2, const SimTK::Vector_<Vec3>& knots) const {
        
        double length = 0.0;
        for (int i = 0; i < knots.size() - 1; ++i) {
            length += (knots[i + 1] - knots[i]).norm();
        }

        length += (aPoint1 - knots[0]).norm();
        length += (knots[knots.size() - 1] - aPoint2).norm();
        return length;
    }


    SimTK::Vector_<SimTK::Vec3> WrapMesh::solveBlockTridiagonal(
        SimTK::Vector_<SimTK::Mat33>& A_3d_mat,
        SimTK::Vector_<SimTK::Mat33>& B_3d_mat,
        SimTK::Vector_<SimTK::Mat33>& C_3d_mat,
        SimTK::Vector_<SimTK::Vec3>& D_3d_mat) const
    {
        int n = A_3d_mat.size(); // Number of blocks
        //A : 3D array of diagonal blocks(m x m x n)
        // B : 3D array of upper diagonal blocks(m x m x n - 1)
        // C : 3D array of lower diagonal blocks(m x m x n - 1)
        // D : 2D array of right - hand side vectors(m x n)
        // 
        // Forward elimination
        SimTK::Mat33 L; // Multipliers
        SimTK::Vector_<SimTK::Vec3> x(n);   // Solution vector

        for (int i = 1; i < n-1; ++i) {
            L = C_3d_mat[i - 1] * A_3d_mat[i - 1].invert(); // Compute multiplier
            A_3d_mat[i] = A_3d_mat[i] - L * B_3d_mat[i - 1]; // Update diagonal block
            D_3d_mat[i] = D_3d_mat[i] - L * D_3d_mat[i - 1]; // Update RHS
        }

        // Back substitution
        x[n - 1] = A_3d_mat[n - 1].invert() * D_3d_mat[n - 1]; // Solve last block
        for (int i = n - 2; i >= 0; --i) {
            x[i] = A_3d_mat[i].invert() * (D_3d_mat[i] - B_3d_mat[i] * x[i + 1]);
        }

        return x;
    }

    void WrapMesh::generateDecorations(bool fixed, const ModelDisplayHints& hints, const SimTK::State& state,
        SimTK::Array_<SimTK::DecorativeGeometry>& appendToThis) const
    {

        Super::generateDecorations(fixed, hints, state, appendToThis);
        if (!fixed) return;

        if (hints.get_show_wrap_geometry()) {
            const Appearance& defaultAppearance = get_Appearance();
            if (!defaultAppearance.get_visible()) return;
            const Vec3 color = defaultAppearance.get_color();
            const auto X_BP = calcWrapGeometryTransformInBaseFrame();

            //std::cout << "FILE: " << get_mesh_file() << std::endl;
            /*
            appendToThis.push_back(
                SimTK::DecorativeMeshFile("lenhart2015-R-femur-bone_remesh.stl"));
            
            */
            appendToThis.push_back(
                SimTK::DecorativeMeshFile(get_mesh_file())
                .setTransform(X_BP)
                .setColor(color).setOpacity(defaultAppearance.get_opacity())
                .setRepresentation(defaultAppearance.get_representation())
                .setBodyId(getFrame().getMobilizedBodyIndex()));


            Array<int> num_verty = _mesh_grid.getNumVertices();
            Array<int> vert_ind(0, 3, 3);
            for (int x = 0; x < num_verty[0]; ++x) {
                for (int y = 0; y < num_verty[1]; ++y) {
                    for (int z = 0; z < num_verty[2]; ++z) {
                        vert_ind[0] = x;
                        vert_ind[1] = y;
                        vert_ind[2] = z;           

                        SimTK::Vec3 vert_point = _mesh_grid.getVertexPoint(vert_ind);
                        //double vert_dist = _mesh_grid.getVertexSignedDistance(vert_ind);
                        double vert_dist = _mesh_grid.calcSignedDistance(vert_point);
                        if (vert_dist < 0) {
                            SimTK::DecorativeSphere dec_sphere(0.001);
                            SimTK::Transform T = SimTK::Transform(vert_point) * X_BP;
                            dec_sphere.setTransform(T);
                            dec_sphere.setBodyId(getFrame().getMobilizedBodyIndex());
                            appendToThis.push_back(dec_sphere);
                        }
                    }
                }
            }
            
            
                
        }


    }
} // namespace OpenSim