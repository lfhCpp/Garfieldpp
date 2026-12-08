/**
 * @file rotation_symmetry_2d.cc
 * @author Ondrej Kolar <ondrej.kolar@vut.cz>
 * 
 * @brief The code demonstrates importing a 2D finite element map and using
 * rotational symmetry to model a 3D component.
 * 
 * The included 2D FEM field is a semi-cross section of a cylindrical chamber
 * with a thin anode wire along the Y axis.
 * 
 */

#include <TCanvas.h>
#include <TLatex.h>
#include <TApplication.h>

#include "Garfield/ViewField.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/ComponentElmer2d.hh"

using namespace Garfield;

int main(int argc, char * argv[]) {

    // Dimensions in cm
    const double rwire = 0.001; // Anode wire radius
    const double rcyli = 2.0; // Inner chamber radius
    const double lcyli = 5.0; // Full cylinder length

    // E field intensity range - used for plot range
    const double eMin = -2.5e4;
    const double eMax =  2.5e4;


    TApplication app("app", &argc, argv);


    MediumMagboltz gas;
    gas.SetComposition("H2", 100.);
    gas.SetTemperature(293.15);
    gas.SetPressure(4000.0);

    ComponentElmer2d elm("counter_cylinder/mesh.header",
                        "counter_cylinder/mesh.elements",
                        "counter_cylinder/mesh.nodes",
                        "counter_cylinder/dielectrics.dat",
                        "counter_cylinder/counter_cylinder.result", "mm");
    elm.SetGas(&gas);
    elm.EnableRotationSymmetryY(true);


    Sensor sensor;
    sensor.AddComponent(&elm);

    const double sensor_ext = 0.1; // Small extra space
    const double axis_x = rcyli + sensor_ext;
    const double axis_y = lcyli/2 + sensor_ext;
    const double axis_z = axis_x;
    sensor.SetArea(-axis_x, -axis_y, -axis_z, axis_x, axis_y, axis_z);


    // ----------------------------------- PLOTS -----------------------------------
    // Create a single large canvas and divide into 4 columns by 3 rows
    TCanvas* cAll = new TCanvas("cAll", "Rotational symmetry 2d example", 4*300, 3*300);
    cAll->Divide(4, 3);

    // Arrays to define variables to plot in columns
    const char* plotVars[4] = {"e", "ex", "ez", "v"};
    
    // Arrays with labels
    const char* rowLabels[3] = {"XY plane", "XZ plane", "ZY plane"};
    const char* colLabels[4] = {"E", "Ex", "Ez", "V"};
    
    // ViewField object pointer array
    ViewField* views[12];

    int padIndex = 1; // TPad indexing starts at 1

    // Get range values
    double vMin, vMax;
    sensor.GetVoltageRange(vMin, vMax);

    // Row loop: 3 planes (0=XY, 1=XZ, 2=ZY)
    for (int iPlane = 0; iPlane < 3; ++iPlane) {
        // Column loop: 4 variables ("e", "ex", "ez", "v")
        for (int iVar = 0; iVar < 4; ++iVar) {
            
            // Select the correct sub-pad
            cAll->cd(padIndex);

            // Create a new ViewField for the sub-plot
            views[padIndex - 1] = new ViewField();
            views[padIndex - 1]->SetSensor(&sensor);
            views[padIndex - 1]->SetCanvas((TPad*)gPad);
            views[padIndex - 1]->SetNumberOfContours(100);

            // Set ranges
            if (iVar == 3) { // Column with voltage sub-plots
                views[padIndex - 1]->SetVoltageRange(vMin, vMax);
            } else { // Columns with E field sub-plots
                views[padIndex - 1]->SetElectricFieldRange(eMin, eMax);
            }

            // Set the correct plane
            if (iPlane == 0) {
                views[padIndex - 1]->SetPlaneXY();
            } else if (iPlane == 1) {
                views[padIndex - 1]->SetPlaneXZ();
            } else if (iPlane == 2) {
                views[padIndex - 1]->SetPlaneZY();
            }

            // Plot the variable
            views[padIndex - 1]->PlotContour(plotVars[iVar]);
            gPad->Update(); 

            // --- LABELS ---
            TLatex* tex = new TLatex();
            tex->SetNDC(); // Use coordinates from 0.0 to 1.0 relative to the pad
            tex->SetTextSize(0.06); 
            tex->SetTextFont(42);
            // Draw the column labels at the top of first row
            if (iPlane == 0) {
                tex->SetTextAlign(21); // Bottom-center text alignment
                // Draw at top center
                tex->DrawLatex(0.5, 0.95, colLabels[iVar]); 
            }
            // Draw the row labels on the left of the first column
            if (iVar == 0) {
                tex->SetTextAlign(21); // Bottom-center text alignment
                tex->SetTextAngle(90);
                // Draw at left center
                tex->DrawLatex(0.05, 0.5, rowLabels[iPlane]); 
            }

            padIndex++;
        }
    }
    // Update the master canvas to draw everything
    cAll->Update();


    app.Run();

    return 0;
}