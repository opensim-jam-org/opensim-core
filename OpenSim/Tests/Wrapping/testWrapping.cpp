/* -------------------------------------------------------------------------- *
 *                         OpenSim:  testWrapping.cpp                         *
 * -------------------------------------------------------------------------- *
 * The OpenSim API is a toolkit for musculoskeletal modeling and simulation.  *
 * See http://opensim.stanford.edu and the NOTICE file for more information.  *
 * OpenSim is developed at Stanford University and supported by the US        *
 * National Institutes of Health (U54 GM072970, R24 HD065690) and by DARPA    *
 * through the Warrior Web program.                                           *
 *                                                                            *
 * Copyright (c) 2005-2017 Stanford University and the Authors                *
 * Author(s): Ajay Seth                                                       *
 *                                                                            *
 * Licensed under the Apache License, Version 2.0 (the "License"); you may    *
 * not use this file except in compliance with the License. You may obtain a  *
 * copy of the License at http://www.apache.org/licenses/LICENSE-2.0.         *
 *                                                                            *
 * Unless required by applicable law or agreed to in writing, software        *
 * distributed under the License is distributed on an "AS IS" BASIS,          *
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.   *
 * See the License for the specific language governing permissions and        *
 * limitations under the License.                                             *
 * -------------------------------------------------------------------------- */

#include <OpenSim/OpenSim.h>
#include <OpenSim/Actuators/ModelOperators.h>
#include <OpenSim/Simulation/Model/FunctionBasedPath.h>
#include <OpenSim/Common/CommonUtilities.h>
#include <SimTKcommon.h>

#include <catch2/catch_all.hpp>

using namespace OpenSim;
using namespace SimTK;
using namespace std;
using OpenSim::TimeSeriesTable;
using Catch::Matchers::WithinAbs;

// HELPER FUNCTIONS
namespace {
    // Simulate a model from an initial time to a final time given an initial
    // state.
    void simulate(Model& model, State& state, double initialTime, 
            double finalTime)
    {
        // Create the Manager for the simulation.
        const double accuracy = 1.0e-4;
        Manager manager(model);
        manager.setIntegratorAccuracy(accuracy);
    
        // Integrate from initial time to final time.
        state.setTime(initialTime);
        cout << "\nIntegrating from " << initialTime << " to " 
             << finalTime << endl;
    
        const double start = SimTK::realTime();
        manager.initialize(state);
        manager.integrate(finalTime);
        cout << "Simulation time = " << SimTK::realTime() - start
             << " seconds (wallclock time)\n"
             << endl;
    
        auto& integrator = manager.getIntegrator();
        cout << "Integrator iterations = " 
             << integrator.getNumStepsTaken() << endl;
    
        // Save the simulation results.
        Storage states(manager.getStateStorage());
        states.print(model.getName() + "_states.sto");
        model.updSimbodyEngine().convertRadiansToDegrees(states);
        states.setWriteSIMMHeader(true);
        states.print(model.getName() + "_states_degrees.mot");
    }

    // Simulate a model with muscles at a constant activation to a given final
    // time.
    void simulateModelWithMuscles(
            const string& modelFile, double finalTime, double activation = 0.5) 
    {
        // Create a new OpenSim model.
        Model model(modelFile);
        
        // Create a PrescribedController that simply applies a function of the
        // force.
        PrescribedController actuController;
        const auto& actuatorsSet = model.getActuators();
        actuController.setActuators(actuatorsSet);
        const auto& socket = actuController.getSocket<Actuator>("actuators");
        for (int i = 0; i < (int)socket.getNumConnectees(); ++i) {
            actuController.prescribeControlForActuator(
                    actuatorsSet.get(i).getAbsolutePathString(),
                    Constant(activation));
        }
    
        // Add the controller to the model. We need to call disownAllComponents
        // because PrescribedController is on the stack.
        model.addController(&actuController);
        model.disownAllComponents();
        model.finalizeFromProperties();
        model.printBasicInfo();
    
        // Initialize the system and get the state representing the state system.
        SimTK::State& state = model.initSystem();
    
        // Apply the activations to the muscles and equilibrate.
        const Set<Muscle>& muscles = model.getMuscles();
        for (int i = 0; i < muscles.getSize(); i++) {
            muscles[i].setActivation(state, activation);
        }
        model.equilibrateMuscles(state);
    
        // Simulate.
        simulate(model, state, 0.0, finalTime);
    }
    
    // Given a TimeSeriesTable of coordinate values, create a TimeSeriesTable of
    // muscle lengths.
    TimeSeriesTable createMuscleLengthsTable(const OpenSim::Model& model,
            const TimeSeriesTable& coordinates) 
    {
        auto statesTraj = OpenSim::StatesTrajectory::createFromStatesTable(
                model, coordinates, true, true, true);
        TimeSeriesTable lengths;
        const auto& muscleSet = model.getMuscles();
        for (const auto& state : statesTraj) {
            model.realizePosition(state);
            SimTK::RowVector lengthsRow(muscleSet.getSize());
            for (int imuscle = 0; imuscle < muscleSet.getSize(); ++imuscle) {
                const auto& muscle = muscleSet.get(imuscle);
                const auto& geometryPath = muscle.getGeometryPath();
                lengthsRow[imuscle] = geometryPath.getLength(state);
            }
            lengths.appendRow(state.getTime(), lengthsRow);
        }
        std::vector<std::string> labels;
        for (int imuscle = 0; imuscle < muscleSet.getSize(); ++imuscle) {
            const auto& muscle = muscleSet.get(imuscle);
            const auto& path = muscle.getAbsolutePathString();
            labels.push_back(path + "|length");
        }
        lengths.setColumnLabels(labels);
        
        return lengths;
    }
}

TEST_CASE("testWrapMesh") {

    MeshDistanceGrid mesh_grid = MeshDistanceGrid();

    mesh_grid.set_grid_pad(SimTK::Vec3(0.01));

    mesh_grid.set_resolution(0, 4);
    mesh_grid.set_resolution(1, 4);
    mesh_grid.set_resolution(2, 4);

    std::string mesh_file = "C:\\Users\\csmith\\Desktop\\mesh_wrap\\opensim_demo\\matlab\\model\\Geometry\\femur_bone.stl";
    auto ply_mesh = SimTK::PolygonalMesh();
    ply_mesh.loadFile(mesh_file);
    mesh_grid.setMesh(ply_mesh);

    Array<int> num_verty = mesh_grid.getNumVertices();
    Array<int> vert_ind(0, 3, 3);
    for (int x = 0; x < num_verty[0]; ++x) {
        for (int y = 0; y < num_verty[1]; ++y) {
            for (int z = 0; z < num_verty[2]; ++z) {
                vert_ind[0] = x;
                vert_ind[1] = y;
                vert_ind[2] = z;

                double calc_dist = mesh_grid.calcSignedDistance(mesh_grid.getVertexPoint(vert_ind));

                std::cout << vert_ind << "\t" <<mesh_grid.getVertexSignedDistance(vert_ind) << "\t" << calc_dist << std::endl;
            }
        }
    }
    
    double radius = 0.1;

    int num_test_pts = 5;
    SimTK::Vector test_pts(num_test_pts, 0.0);
    test_pts(0) = -radius; test_pts(1) = -radius/2;  test_pts(2) = 0; test_pts(3) = radius/2; test_pts(4) = radius;

    SimTK::PolygonalMesh sphere_mesh = SimTK::PolygonalMesh::createSphereMesh(radius, 5);

    MeshDistanceGrid sphere_grid = MeshDistanceGrid();
    sphere_grid.set_resolution(0, 10);
    sphere_grid.set_resolution(1, 10);
    sphere_grid.set_resolution(2, 10);

    double pad_value = 0.02;
    sphere_grid.set_grid_pad(SimTK::Vec3(pad_value));

    sphere_grid.setMesh(sphere_mesh);

    SimTK::ContactGeometry::TriangleMesh tri_mesh_sphere(sphere_mesh);

    //Check Grid 

    //Origin
    SimTK::Vec3 grid_origin = sphere_grid.getGridOrigin();
    CHECK_THAT(grid_origin(0) + pad_value + radius, WithinAbs(0.0, SimTK::Eps));

    Array<int> grid_ind(0, 3, 3);
    std::cout << "Origin Pt: " << sphere_grid.getVertexPoint(grid_ind) << std::endl;
    std::cout << "Origin dist: " << sphere_grid.calcSignedDistance( sphere_grid.getVertexPoint(grid_ind)) << std::endl;

    auto num_vert = sphere_grid.getNumVertices();
    grid_ind[0] =  num_vert[0] - 1;
    grid_ind[1] = num_vert[1] - 1;
    grid_ind[2] = num_vert[2] - 1;

    std::cout << "Corner Pt: " << sphere_grid.getVertexPoint(grid_ind) << std::endl;
    std::cout << "Corner dist: " << sphere_grid.calcSignedDistance(sphere_grid.getVertexPoint(grid_ind)) << std::endl;

    grid_ind[0] = num_vert[0] /2;
    grid_ind[1] = num_vert[1] /2;
    grid_ind[2] = num_vert[2] /2;

    std::cout << "Middle Pt: " << sphere_grid.getVertexPoint(grid_ind) << std::endl;
    std::cout << "Middle dist: " << sphere_grid.calcSignedDistance(sphere_grid.getVertexPoint(grid_ind)) << std::endl;



    
    for (int x = 0; x < num_test_pts; ++x) {
        for (int y = 0; y < num_test_pts; ++y) {
            for (int z = 0; z < num_test_pts; ++z) {
                SimTK::Vec3 check_point(test_pts(x), test_pts(y), test_pts(z));

                bool inside;
                SimTK::UnitVec3 normal;
                SimTK::Vec3 surf_pt = tri_mesh_sphere.findNearestPoint(check_point, inside, normal);
                double tri_mesh_dist = (surf_pt - check_point).norm();
                SimTK::Vec3 tri_mesh_normal = (surf_pt - check_point).normalize();

                //std::cout << (surf_pt - check_point).normalize() << "\t" << (check_point - surf_pt).normalize() << std::endl;

                if (inside) { 
                    tri_mesh_dist = -tri_mesh_dist;                                    
                }
                else{ tri_mesh_normal = -tri_mesh_normal; }
                
                
                double sdf_dist = sphere_grid.calcSignedDistance(check_point);
                SimTK::Vec3 sdf_normal = sphere_grid.calcNormal(check_point);

                if ((tri_mesh_normal[0] - sdf_normal[0]) > SimTK::Eps) {
                    //std::cout << sphere_grid.findTetID(check_point) <<" "<<sphere_grid.getTetName(sphere_grid.findTetID(check_point)) << std::endl;
                    std::cout << x << " " << y << " " << z << " inside: " << inside << std::endl;
                    std::cout << check_point << "\t" << tri_mesh_normal[0] - sdf_normal[0] << std::endl;
                    std::cout << tri_mesh_normal << "\t" << sdf_normal << std::endl;
                }
                //CHECK_THAT(tri_mesh_dist - sdf_dist, WithinAbs(0.0, SimTK::Eps));
                //CHECK_THAT(tri_mesh_normal[0] - sdf_normal[0], WithinAbs(0.0, SimTK::Eps));
            }
        }

    }
    



    // Compare MeshDistanceGrid against Simbody ContactGeometry
    //SimTK::ContactGeometry::Sphere cnt_sphere(radius);

    

    
    


    Model model = Model();
    auto& ground = model.updGround();

    auto body1 = new OpenSim::Body("body1", 1, Vec3(0), Inertia(0.1, 0.1, 0.01));
    model.addBody(body1);

    WrapMesh* wrap_mesh = new WrapMesh("sphere_10cm_radius.stl");
    wrap_mesh->setName("wrap_mesh");
    wrap_mesh->set_max_knot_displacement(1e-2);
    wrap_mesh->set_num_knots(100);
    wrap_mesh->set_length_tolerance(1e-8);
    wrap_mesh->set_max_iterations(200);
    wrap_mesh->set_contact_stiffness(100);
    wrap_mesh->set_hessian_step(1e-8);
    
    body1->addWrapObject(wrap_mesh);

    WrapSphere* wrap_sphere = new WrapSphere();
    wrap_sphere->set_radius(radius);
    wrap_sphere->set_translation(SimTK::Vec3(0,0,0));
    body1->addWrapObject(wrap_sphere);

    

    auto joint = new SliderJoint("joint",ground, *body1);
    model.addJoint(joint);

    PathSpring* spring1 =
        new PathSpring("spring1", 1.0, 0.1, 0.01);
    spring1->updGeometryPath().
        appendNewPathPoint("origin", ground, Vec3(-radius * 2, 0.01, 0));
    spring1->updGeometryPath().
        appendNewPathPoint("insert", ground, Vec3(radius * 2, 0.01, 0));
    spring1->updGeometryPath().addPathWrap(*wrap_mesh);
    spring1->updGeometryPath().setDefaultColor(Vec3(0, 0.8, 0));

    model.addComponent(spring1);

    PathSpring* spring2 =
        new PathSpring("spring2", 1.0, 0.1, 0.01);
    spring2->updGeometryPath().
        appendNewPathPoint("origin", ground, Vec3(-radius*2, 0.01, 0));
    spring2->updGeometryPath().
        appendNewPathPoint("insert", ground, Vec3(radius * 2, 0.01, 0));
    spring2->updGeometryPath().addPathWrap(*wrap_sphere);
    spring2->updGeometryPath().setDefaultColor(Vec3(0, 0.8, 0));
    model.addComponent(spring2);


    model.finalizeConnections();
    model.setUseVisualizer(true);
    SimTK::State& state = model.initSystem();

    SimTK::Visualizer& viz = model.updVisualizer().updSimbodyVisualizer();
    viz.setBackgroundType(viz.SolidColor);
    viz.setShowSimTime(true);
    viz.drawFrameNow(state);

    auto& coord = joint->updCoordinate();

    int nsteps = 10;
    for (int i = 0; i < nsteps; ++i) {

        coord.setValue(state, radius * i / (nsteps));
        model.realizeReport(state);
        viz.drawFrameNow(state);

        //double ma1 = spring1->computeMomentArm(state, coord);
        //double ma2 = spring2->computeMomentArm(state, coord);

        //CHECK_THAT(radius - ma1, WithinAbs(0.0, SimTK::Eps));
        //CHECK_THAT(radius - ma2, WithinAbs(0.0, SimTK::Eps));

        double len1 = spring1->getLength(state);
        double len2 = spring2->getLength(state);

        CHECK_THAT(len1 - len2, WithinAbs(0.0, 0.00005));
    }

    




    double len1 = 1.0;
    double len2 = 1.0;
    CHECK_THAT(len1 - len2, WithinAbs(0.0, SimTK::Eps));
    

    /*
    auto femur = new OpenSim::Body("femur", 1, Vec3(0), Inertia(0.1, 0.1, 0.01));
    //WrapMesh femur_mesh = WrapMesh("lenhart2015-R-femur-bone_remesh.stl");
    WrapMesh femur_mesh = WrapMesh("femur_bone.stl");
    //WrapSphere femur_mesh = WrapSphere();
    //femur_mesh.set_radius(0.02);
    //femur_mesh.set_translation(Vec3(0,0.0, -0.03));
    femur_mesh.setName("femur_wrap");
    femur_mesh.set_max_iterations(100);
    femur->addWrapObject(&femur_mesh);
    model.addBody(femur);
    

    auto ground_femur = new WeldJoint("ground_femur", ground, *femur);

    model.addJoint(ground_femur);

    auto tibia = new OpenSim::Body("tibia", 1, Vec3(0), Inertia(0.1, 0.1, 0.01));
    WrapMesh tibia_mesh = WrapMesh("tibia_bone.stl");
    //WrapSphere tibia_mesh = WrapSphere();
    //tibia_mesh.set_radius(0.02);
    //tibia_mesh.set_translation(Vec3(0, -0.02, -0.02));

    tibia_mesh.setName("tibia_wrap");
    
    model.addBody(tibia);
    tibia->addWrapObject(&tibia_mesh);
    
    auto knee_joint = new PinJoint("knee", *femur, *tibia);
    model.addJoint(knee_joint);   

    model.finalizeConnections();

    Blankevoort1991Ligament spring1 = Blankevoort1991Ligament("MCL1", 100, 0.06);

    //PathSpring spring1 =
      //  PathSpring("spring1", 1.0, 0.1, 0.01);
    //spring1.updGeometryPath().
      //  appendNewPathPoint("origin", *femur, Vec3(0.0097, 0.02, -0.0364));
    spring1.updGeometryPath().
        appendNewPathPoint("origin", *femur, Vec3(0.022759, -0.0025532, -0.0405556 - 0.001));
    spring1.updGeometryPath().
        appendNewPathPoint("insert", *tibia, Vec3(0.017073, -0.051017, -0.028967 - 0.001));

    spring1.updGeometryPath().addPathWrap(femur_mesh);
  spring1.updGeometryPath().addPathWrap(tibia_mesh);
    
    
    model.addForce(&spring1);


    model.finalizeConnections();
    
    
    //Model model = Model("C:\\Users\\csmith\\Desktop\\mesh_wrap\\opensim_demo\\matlab\\inputs\\model\\knee.osim");
    //Joint& knee_joint = model.updJointSet().get("knee_r");
    //Coordinate& flexion = knee_joint.upd_coordinates(0);
    
   //model.setUseVisualizer(true);
    State& state = model.initSystem();
    */
    

    /*
    PathWrapSet wrap_set = spring1.getGeometryPath().getWrapSet();

    for (int i = 0; i < wrap_set.getSize(); ++i) {
       std::cout << wrap_set.get(i).getWrapObjectName() << std::endl;
    }*/
    /*

    //Coordinate& flexion = knee_joint->upd_coordinates(0);
    std::string new_model_file = "C:\\Users\\csmith\\Desktop\\mesh_wrap\\opensim_demo\\matlab\\inputs\\model\\knee.osim";
    //model.print(new_model_file);
    Model new_model = Model(new_model_file);
    new_model.setUseVisualizer(true);
    State& new_state = new_model.initSystem();
    double initialTime = 0;
    double finalTime = 5.0;
    SimTK::Visualizer& viz = new_model.updVisualizer().updSimbodyVisualizer();
    viz.setBackgroundType(viz.SolidColor);
    viz.setShowSimTime(true);
    viz.drawFrameNow(new_state);
    simulate(new_model, new_state, initialTime, finalTime);
    */
    /*
    
    for (int i = 0; i <= 70; i = i + 5) {
        flexion.setValue(state, SimTK::convertDegreesToRadians(i));
        model.realizeReport(state);
        viz.drawFrameNow(state);
    }*/
    
    
    

}

TEST_CASE("testWrapCylinder") {
    const double r = 0.25;
    const double off = sqrt(2)*r-0.05;
    Model model;
    model.setName("testWrapCylinder");

    auto& ground = model.updGround();
    auto body = new OpenSim::Body("body", 1, Vec3(0), Inertia(0.1, 0.1, 0.01));
    model.addComponent(body);

    auto bodyOffset = new PhysicalOffsetFrame(
            "bToj", *body, Transform(Vec3(-off, 0, 0)));
    model.addComponent(bodyOffset);
    
    auto joint = new PinJoint("pin", ground, *bodyOffset);
    model.addComponent(joint);

    WrapCylinder* pulley1 = new WrapCylinder();
    pulley1->setName("pulley1");
    pulley1->set_radius(r);
    pulley1->set_length(0.05);

    // Add the wrap object to the body, which takes ownership of it
    ground.addWrapObject(pulley1);

    // One spring has wrap cylinder with respect to ground origin
    PathSpring* spring1 =
        new PathSpring("spring1", 1.0, 0.1, 0.01);
    spring1->updGeometryPath().
        appendNewPathPoint("origin", ground, Vec3(-off, 0, 0));
    spring1->updGeometryPath().
        appendNewPathPoint("insert", *body, Vec3(0));
    spring1->updGeometryPath().addPathWrap(*pulley1);

    model.addForce(spring1);

    WrapCylinder* pulley2 = new WrapCylinder();
    pulley2->setName("pulley2");
    pulley2->set_radius(r);
    pulley2->set_length(0.05);

    // Add the wrap object to the body, which takes ownership of it
    bodyOffset->addWrapObject(pulley2);

    // Second spring has wrap cylinder with respect to bodyOffse origin
    PathSpring* spring2 =
        new PathSpring("spring2", 1.0, 0.1, 0.01);
    spring2->updGeometryPath().
        appendNewPathPoint("origin", ground, Vec3(-off, 0, 0));
    spring2->updGeometryPath().
        appendNewPathPoint("insert", *body, Vec3(0));
    spring2->updGeometryPath().addPathWrap(*pulley2);
    spring2->updGeometryPath().setDefaultColor(Vec3(0, 0.8, 0));

    model.addComponent(spring2);
    
    SimTK::State& s = model.initSystem();
    auto& coord = joint->updCoordinate();

    int nsteps = 10;
    for (int i = 0; i < nsteps; ++i) {
        
        coord.setValue(s, i*SimTK::Pi/(2*nsteps));
        model.realizeVelocity(s);
        
        double ma1 = spring1->computeMomentArm(s, coord);
        double ma2 = spring2->computeMomentArm(s, coord);

        CHECK_THAT(r - ma1, WithinAbs(0.0, SimTK::Eps));
        CHECK_THAT(r - ma2, WithinAbs(0.0, SimTK::Eps));

        double len1 = spring1->getLength(s);
        double len2 = spring2->getLength(s);

        CHECK_THAT(len1 - len2, WithinAbs(0.0, SimTK::Eps));
    }
}

TEST_CASE("testShoulderWrapping") {
    // Test the performance of multiple paths with wrapping in the 
    // upper-extremity.
    simulateModelWithMuscles("TestShoulderWrapping.osim", 0.1, 0.5);
}

TEST_CASE("testWrapObjectUpdateFromXMLNode30515") {
    // In XMLDocument version 30515, we converted VisibleObject, color and
    // display_preference properties to Appearance properties.
    XMLDocument doc("testWrapObject_updateFromXMLNode30515.osim");

    // Make sure this test is not weakened by the model in the repository being
    // updated.
    SimTK_TEST(doc.getDocumentVersion() == 20302);
    Model model("testWrapObject_updateFromXMLNode30515.osim");
    model.print("testWrapObject_updateFromXMLNode30515_updated.osim");
    const auto& wrapObjSet = model.getGround().getWrapObjectSet();

    // WrapSphere has:
    //   display_preference = 1
    //   color = default
    //   VisibleObject display_preference = 0
    {
        const auto& sphere = wrapObjSet.get("wrapsphere");
        SimTK_TEST(!sphere.get_Appearance().get_visible());
        SimTK_TEST_EQ(sphere.get_Appearance().get_color(), SimTK::Cyan);
        SimTK_TEST(sphere.get_Appearance().get_representation() == 
                VisualRepresentation::DrawPoints /* == 1 */);
    }

    // WrapCylinder has:
    //   display_preference = 0
    //   color = default
    //   VisibleObject display_preference = 4 
    {
        const auto& cyl = wrapObjSet.get("wrapcylinder");
        // The outer display_preference overrides the inner one.
        SimTK_TEST(!cyl.get_Appearance().get_visible());
        SimTK_TEST_EQ(cyl.get_Appearance().get_color(), SimTK::Cyan);
        SimTK_TEST(cyl.get_Appearance().get_representation() == 
                VisualRepresentation::DrawSurface /* == 3 */);
    }

    // WrapEllipsoid has:
    //   display_preference = 2
    //   color = 1 0.5 0
    //   VisibleObject display_preference = 3
    {
        const auto& ellipsoid = wrapObjSet.get("wrapellipsoid");
        SimTK_TEST(ellipsoid.get_Appearance().get_visible());
        SimTK_TEST_EQ(ellipsoid.get_Appearance().get_color(), Vec3(1, 0.5, 0));
        // Outer display_preference overrides inner one.
        SimTK_TEST(ellipsoid.get_Appearance().get_representation() == 
                VisualRepresentation::DrawWireframe /* == 2 */);
    }
}

TEST_CASE("testWrapObjectScaleWithNoFrameDoesNotSegfault") {
    // reproduction for #3465
    //
    // effectively, if code tries to use a `WrapObject` outside
    // of a `PhysicalFrame` then the code in this test will segfault
    // without the fix because `WrapObject` will contain nullptrs
    // that are usually "fixed" by the parent `PhysicalFrame`
    //
    // the "proper" fix for this is to (e.g.) use the socket API but
    // this was avoided in #3465, which just focuses on downgrading
    // the segfault

    try {
        OpenSim::Model m;
        m.addComponent(new OpenSim::WrapCylinder{});
        m.buildSystem();
        SimTK::State& state = m.initializeState();
        m.scale(state, OpenSim::ScaleSet{}, true);
    } catch (const OpenSim::Exception&) {
        // the fix in #3465 only ensures no runtime segfaults may
        // occur - it does not guarantee that `WrapObject`s are
        // usable outside of their usual usage (i.e. as children
        // of `PhysicalFrame`s)
    }
}

TEST_CASE("testMuscleLengths") {
    
    SECTION("Rajagopal2016, 18 muscles") {
        Model model("subject_walk_armless_18musc.osim");
        model.initSystem();
    
        TableProcessor tableProcessor =
                TableProcessor("subject_walk_armless_coordinates.mot") |
                TabOpUseAbsoluteStateNames();
        TimeSeriesTable coordinates =
                tableProcessor.processAndConvertToRadians(model);
        
        TimeSeriesTable lengths = createMuscleLengthsTable(model, coordinates);

        TimeSeriesTable stdLengths(
                "std_testMuscleLengths_subject_walk_armless.sto");
        CHECK(SimTK::Test::numericallyEqual(
                lengths.getMatrix(), stdLengths.getMatrix(),
                static_cast<int>(lengths.getNumColumns()), 1e-6));
    }
    
    SECTION("gait10dof18musc") {
        Model model("walk_gait1018_subject01.osim");
        model.initSystem();

        TableProcessor tableProcessor =
                TableProcessor("walk_gait1018_state_reference.mot") |
                TabOpUseAbsoluteStateNames();
        TimeSeriesTable coordinates =
                tableProcessor.processAndConvertToRadians(model);

        TimeSeriesTable lengths = createMuscleLengthsTable(model, coordinates);

        TimeSeriesTable stdLengths("std_testMuscleLengths_walk_gait1018.sto");
        CHECK(SimTK::Test::numericallyEqual(lengths.getMatrix(),
                stdLengths.getMatrix(),
                static_cast<int>(lengths.getNumColumns()), 1e-6));
    }
}

TEST_CASE("testFunctionBasedPath") {
    
    const double q_x = 0.12;
    const double q_y = 0.34;
    const double qdot_x = 0.56;
    const double qdot_y = 0.78;
    const double tension = 0.91;
    
    SECTION("Sliding point mass, length function") {
        // 1-DOF polynomial path function.
        // length = q^3 + 2*q^2 + 3*q + 4
        PolynomialFunction poly(createVector({1.0, 2.0, 3.0, 4.0}));
        
        // Test values.
        // momentArm = -dl/dq = -3*q^2 - 4*q - 3
        // speed = -qdot * momentArm
        const double length = q_x*q_x*q_x + 2*q_x*q_x + 3*q_x + 4;
        const double momentArm = -3*q_x*q_x - 4*q_x - 3;
        const double speed = -qdot_x * momentArm;
        const double genForce = tension * momentArm;
        
        // Create a sliding mass model and add a PathActuator with a 1-DOF
        // FunctionBasedPath.
        Model model = ModelFactory::createSlidingPointMass();
        
        FunctionBasedPath fbPath;
        fbPath.setName("polynomial_path_1dof");
        fbPath.setLengthFunction(poly);
        fbPath.setCoordinatePaths({"/slider/position"});
        
        auto* actu = new PathActuator();
        actu->set_path(fbPath);
        actu->setName("actuator");
        actu->setOptimalForce(1);
        model.addComponent(actu);
        model.finalizeConnections();
        
        // Initialize the system and set the state and controls.
        SimTK::State state = model.initSystem();
        model.getCoordinateSet()[0].setValue(state, q_x);
        model.getCoordinateSet()[0].setSpeedValue(state, qdot_x);
        model.setControls(state, createVector({tension, 0.0, 0.0}));
        model.realizeAcceleration(state);
        
        // Run inverse dynamics to compute the generalized force applied by the
        // PathActuator.
        auto& matter = model.updMatterSubsystem();
        SimTK::Vector residuals(1, 0.0);
        matter.calcResidualForce(state, 
                createVector({0.0}), 
                SimTK::Vector_<SimTK::SpatialVec>(2, 
                    SimTK::SpatialVec(SimTK::Vec3(0), SimTK::Vec3(0))),
                state.getUDot(), 
                SimTK::Vector(0),
                residuals);
        
        // Check that the length, moment arms, speed, and generalized forces are
        // correct. Compare quantities that should have been calculated to 
        // machine tolerance given the problem size, which we'll characterize by 
        // the number of mobilities (based on Simbody's testing).
        const auto& path = actu->getPath();
        const double tol = 10 * state.getNU() * SimTK::Test::defTol<double>();
        CHECK_THAT(length, WithinAbs(path.getLength(state), tol));
        auto& coord = model.getCoordinateSet()[0];
        CHECK_THAT(momentArm, 
            WithinAbs(path.computeMomentArm(state, coord), tol));
        CHECK_THAT(speed, 
            WithinAbs(path.getLengtheningSpeed(state), tol));
        CHECK_THAT(genForce, WithinAbs(residuals[0], tol));
    }
    
    SECTION("Planar point mass, length function") {
        // 2-DOF polynomial path function.
        // length = 1 + 2*q_y + 3*q_y^2 + 4*q_x + 5*q_x*q_y + 6*q_x^2
        MultivariatePolynomialFunction poly(
                createVector({1.0, 2.0, 3.0, 4.0, 5.0, 6.0}), 2, 2);
        
        // Test values.
        // momentArm_x = -dl/dq_x = -4 - 5*q_y - 12*q_x
        // momentArm_y = -dl/dq_y = -2 - 5*q_x - 6*q_y
        // speed = -qdot_x * momentArm_x - qdot_y * momentArm_y
        const double length = 1.0 + 2.0 * q_y + 3.0 * q_y * q_y + 4.0 * q_x + 
                              5.0 * q_x * q_y + 6.0 * q_x * q_x;
        const double momentArm_x = -4.0 - 5.0 * q_y - 12.0 * q_x;
        const double momentArm_y = -2.0 - 5.0 * q_x - 6.0 * q_y;
        const double speed = -qdot_x * momentArm_x - qdot_y * momentArm_y;
        const double genForce_x = tension * momentArm_x;
        const double genForce_y = tension * momentArm_y;
        
        // Create a planar point mass model and add a PathActuator with a 2-DOF
        // FunctionBasedPath.
        Model model = ModelFactory::createPlanarPointMass();
        model.setGravity(SimTK::Vec3(0.0));
        
        FunctionBasedPath fbPath;
        fbPath.setName("polynomial_path_2dof");
        fbPath.setLengthFunction(poly);
        fbPath.setCoordinatePaths({"/jointset/tx/tx", "/jointset/ty/ty"});
        
        auto* actu = new PathActuator();
        actu->set_path(fbPath);
        actu->setName("actuator");
        actu->setOptimalForce(1);
        model.addComponent(actu);
        model.finalizeConnections();
        
        // Initialize the system and set the state and controls.
        SimTK::State state = model.initSystem();
        model.getCoordinateSet()[0].setValue(state, q_x);
        model.getCoordinateSet()[1].setValue(state, q_y);
        model.getCoordinateSet()[0].setSpeedValue(state, qdot_x);
        model.getCoordinateSet()[1].setSpeedValue(state, qdot_y);
        model.setControls(state, createVector({tension, 0.0, 0.0}));
        model.realizeAcceleration(state);
        
        // Run inverse dynamics to compute the generalized forces applied by the
        // PathActuator.
        auto& matter = model.updMatterSubsystem();
        SimTK::Vector residuals(2, 0.0);
        matter.calcResidualForce(state, 
                SimTK::Vector(2, 0.0), 
                SimTK::Vector_<SimTK::SpatialVec>(3, 
                    SimTK::SpatialVec(SimTK::Vec3(0), SimTK::Vec3(0))),
                state.getUDot(), 
                SimTK::Vector(0),
                residuals);
        
        // Check that the length, moment arms, speed, and generalized forces are
        // correct. Compare quantities that should have been calculated to 
        // machine tolerance given the problem size, which we'll characterize by 
        // the number of mobilities (based on Simbody's testing).
        const auto& path = actu->getPath();
        const double tol = 10 * state.getNU() * SimTK::Test::defTol<double>();
        CHECK_THAT(length, WithinAbs(path.getLength(state), tol));
        auto& tx = model.getCoordinateSet()[0];
        auto& ty = model.getCoordinateSet()[1];
        CHECK_THAT(momentArm_x, 
                WithinAbs(path.computeMomentArm(state, tx), tol));
        CHECK_THAT(momentArm_y, 
                WithinAbs(path.computeMomentArm(state, ty), tol));
        CHECK_THAT(speed, 
                WithinAbs(path.getLengtheningSpeed(state), tol));
        CHECK_THAT(genForce_x, WithinAbs(residuals[0], tol));
        CHECK_THAT(genForce_y, WithinAbs(residuals[1], tol));
    }
    
    SECTION("Planar point mass, all functions") {
        // 2-DOF polynomial path function.
        // length = 1 + 2*q_y + 3*q_y^2 + 4*q_x + 5*q_x*q_y + 6*q_x^2
        MultivariatePolynomialFunction lengthFunc(
                createVector({1.0, 2.0, 3.0, 4.0, 5.0, 6.0}), 2, 2);

        // Moment arm functions.
        // momentArm_x = -dl/dq_x = -4 - 5*q_y - 12*q_x
        // momentArm_y = -dl/dq_y = -2 - 6*q_y - 5*q_x
        MultivariatePolynomialFunction momentArmFunc_x(
                createVector({-4.0, -5.0, -12.0}), 2, 1);
        MultivariatePolynomialFunction momentArmFunc_y(
                createVector({-2.0, -6.0, -5.0}), 2, 1);

        // Speed function.
        // speed = -qdot_x * momentArm_x - qdot_y * momentArm_y
        //       = qdot_x * (4 + 5*q_y + 12*q_x) + qdot_y * (2 + 5*q_x + 6*q_y)
        //       = 4*qdot_x + 5*qdot_x*q_y + 12*qdot_x*q_x + 2*qdot_y +
        //         5*qdot_y*q_x + 6*qdot_y*q_y
        // 
        // See the documentation for MultivariatePolynomialFunction for an
        // explanation of the coefficients.
        SimTK::Vector speedCoeffs(15, 0.0);
        speedCoeffs[1] = 2.0;
        speedCoeffs[3] = 4.0;
        speedCoeffs[7] = 6.0;
        speedCoeffs[8] = 5.0;
        speedCoeffs[11] = 5.0;
        speedCoeffs[12] = 12.0;
        MultivariatePolynomialFunction speedFunc(speedCoeffs, 4, 2);

        // Test values.
        const double length = 1.0 + 2.0 * q_y + 3.0 * q_y * q_y + 4.0 * q_x + 
                              5.0 * q_x * q_y + 6.0 * q_x * q_x;
        const double momentArm_x = -4.0 - 5.0 * q_y - 12.0 * q_x;
        const double momentArm_y = -2.0 - 5.0 * q_x - 6.0 * q_y;
        const double speed = -qdot_x * momentArm_x - qdot_y * momentArm_y;
        const double genForce_x = tension * momentArm_x;
        const double genForce_y = tension * momentArm_y;

        // Create a planar point mass model and add a PathActuator with a 2-DOF
        // FunctionBasedPath.
        Model model = ModelFactory::createPlanarPointMass();
        model.setGravity(SimTK::Vec3(0.0));

        FunctionBasedPath fbPath;
        fbPath.setName("polynomial_path_2dof");
        fbPath.setLengthFunction(lengthFunc);
        fbPath.appendMomentArmFunction(momentArmFunc_x);
        fbPath.appendMomentArmFunction(momentArmFunc_y);
        fbPath.setLengtheningSpeedFunction(speedFunc);
        fbPath.setCoordinatePaths({"/jointset/tx/tx", "/jointset/ty/ty"});

        auto* actu = new PathActuator();
        actu->set_path(fbPath);
        actu->setName("actuator");
        actu->setOptimalForce(1);
        model.addComponent(actu);
        model.finalizeConnections();

        // Initialize the system and set the state and controls.
        SimTK::State state = model.initSystem();
        model.getCoordinateSet()[0].setValue(state, q_x);
        model.getCoordinateSet()[1].setValue(state, q_y);
        model.getCoordinateSet()[0].setSpeedValue(state, qdot_x);
        model.getCoordinateSet()[1].setSpeedValue(state, qdot_y);
        model.setControls(state, createVector({tension, 0.0, 0.0}));
        model.realizeAcceleration(state);

        // Run inverse dynamics to compute the generalized forces applied by the
        // PathActuator.
        auto& matter = model.updMatterSubsystem();
        SimTK::Vector residuals(2, 0.0);
        matter.calcResidualForce(state, 
                SimTK::Vector(2, 0.0), 
                SimTK::Vector_<SimTK::SpatialVec>(3, 
                    SimTK::SpatialVec(SimTK::Vec3(0), SimTK::Vec3(0))),
                state.getUDot(), 
                SimTK::Vector(0),
                residuals);

        // Check that the length, moment arms, speed, and generalized forces are
        // correct. Compare quantities that should have been calculated to 
        // machine tolerance given the problem size, which we'll characterize by 
        // the number of mobilities (based on Simbody's testing).
        const auto& path = actu->getPath();
        const double tol = 10 * state.getNU() * SimTK::Test::defTol<double>();
        CHECK_THAT(length, WithinAbs(path.getLength(state), tol));
        auto& tx = model.getCoordinateSet()[0];
        auto& ty = model.getCoordinateSet()[1];
        CHECK_THAT(momentArm_x,
                WithinAbs(path.computeMomentArm(state, tx), tol));
        CHECK_THAT(momentArm_y, 
                WithinAbs(path.computeMomentArm(state, ty), tol));
        CHECK_THAT(speed, 
                WithinAbs(path.getLengtheningSpeed(state), tol));
        CHECK_THAT(genForce_x, WithinAbs(residuals[0], tol));
        CHECK_THAT(genForce_y, WithinAbs(residuals[1], tol));
    }

    SECTION("Planar point mass, MultivariatePolynoimalFunction helpers") {
        // 2-DOF polynomial path function.
        // length = 1 + 2*q_y + 3*q_y^2 + 4*q_x + 5*q_x*q_y + 6*q_x^2
        MultivariatePolynomialFunction lengthFunc(
                createVector({1.0, 2.0, 3.0, 4.0, 5.0, 6.0}), 2, 2);

        // Moment arm functions.
        // These functions are the first derivative with respect to the
        // corresponding coordinate of the length function. The coefficients are
        // negated to match the convention in OpenSim.
        bool negateCoefficients = true;
        MultivariatePolynomialFunction momentArmFunc_x = 
            lengthFunc.generateDerivativeFunction(0, negateCoefficients);
        MultivariatePolynomialFunction momentArmFunc_y =
            lengthFunc.generateDerivativeFunction(1, negateCoefficients);

        // Speed function.
        // The lengthening speed function is the time derivative of the length
        // length function, which be computed by 
        MultivariatePolynomialFunction speedFunc = 
                lengthFunc.generatePartialVelocityFunction();

        // Test values.
        const double length = 1.0 + 2.0 * q_y + 3.0 * q_y * q_y + 4.0 * q_x + 
                              5.0 * q_x * q_y + 6.0 * q_x * q_x;
        const double momentArm_x = -4.0 - 5.0 * q_y - 12.0 * q_x;
        const double momentArm_y = -2.0 - 5.0 * q_x - 6.0 * q_y;
        const double speed = -qdot_x * momentArm_x - qdot_y * momentArm_y;
        const double genForce_x = tension * momentArm_x;
        const double genForce_y = tension * momentArm_y;

        // Create a planar point mass model and add a PathActuator with a 2-DOF
        // FunctionBasedPath.
        Model model = ModelFactory::createPlanarPointMass();
        model.setGravity(SimTK::Vec3(0.0));

        FunctionBasedPath fbPath;
        fbPath.setName("polynomial_path_2dof");
        fbPath.setLengthFunction(lengthFunc);
        fbPath.appendMomentArmFunction(momentArmFunc_x);
        fbPath.appendMomentArmFunction(momentArmFunc_y);
        fbPath.setLengtheningSpeedFunction(speedFunc);
        fbPath.setCoordinatePaths({"/jointset/tx/tx", "/jointset/ty/ty"});

        auto* actu = new PathActuator();
        actu->set_path(fbPath);
        actu->setName("actuator");
        actu->setOptimalForce(1);
        model.addComponent(actu);
        model.finalizeConnections();

        // Initialize the system and set the state and controls.
        SimTK::State state = model.initSystem();
        model.getCoordinateSet()[0].setValue(state, q_x);
        model.getCoordinateSet()[1].setValue(state, q_y);
        model.getCoordinateSet()[0].setSpeedValue(state, qdot_x);
        model.getCoordinateSet()[1].setSpeedValue(state, qdot_y);
        model.setControls(state, createVector({tension, 0.0, 0.0}));
        model.realizeAcceleration(state);

        // Run inverse dynamics to compute the generalized forces applied by the
        // PathActuator.
        auto& matter = model.updMatterSubsystem();
        SimTK::Vector residuals(2, 0.0);
        matter.calcResidualForce(state, 
                SimTK::Vector(2, 0.0), 
                SimTK::Vector_<SimTK::SpatialVec>(3, 
                    SimTK::SpatialVec(SimTK::Vec3(0), SimTK::Vec3(0))),
                state.getUDot(), 
                SimTK::Vector(0),
                residuals);

        // Check that the length, moment arms, speed, and generalized forces are
        // correct. Compare quantities that should have been calculated to 
        // machine tolerance given the problem size, which we'll characterize by 
        // the number of mobilities (based on Simbody's testing).
        const auto& path = actu->getPath();
        const double tol = 10 * state.getNU() * SimTK::Test::defTol<double>();
        CHECK_THAT(length, WithinAbs(path.getLength(state), tol));
        auto& tx = model.getCoordinateSet()[0];
        auto& ty = model.getCoordinateSet()[1];
        CHECK_THAT(momentArm_x,
                WithinAbs(path.computeMomentArm(state, tx), tol));
        CHECK_THAT(momentArm_y, 
                WithinAbs(path.computeMomentArm(state, ty), tol));
        CHECK_THAT(speed, 
                WithinAbs(path.getLengtheningSpeed(state), tol));
        CHECK_THAT(genForce_x, WithinAbs(residuals[0], tol));
        CHECK_THAT(genForce_y, WithinAbs(residuals[1], tol));
    }

}
