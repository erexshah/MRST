# Advanced CO2 Storage Examples (MRST)

## Files

- `CO2_Storage_Box_Model_Tutorial.m` – Basic homogeneous single-well box model
- `CO2_Storage_Heterogeneous_Fault_Tutorial.m` – Heterogeneous permeability/porosity + sealing fault + radial (z–r) plume plots

## New Features in the Advanced Script

### Heterogeneous Fields
Uses MRST’s `gaussianField` to generate spatially correlated porosity and log-normal permeability fields. Correlation lengths and variance are easy to adjust.

### Sealing Fault
Implemented as a vertical plane of cells with strongly reduced permeability (`fault_perm_multiplier`).  
For more rigorous fault modelling you can later modify face transmissibilities after calling `computeTrans`.

### Radial Plume Visualisation
Two complementary plots:
1. Scatter of every cell in (r, z) space coloured by CO₂ saturation  
2. Radially-binned average saturation vs distance from the injector

These clearly show the buoyancy-driven rise and radial spreading of the plume.

## Usage
Same installation as the basic tutorial.  
Run the advanced script after `startup` and loading the modules.  
All parameters (heterogeneity strength, fault location/strength, injection rate, etc.) are at the top of the file for easy sensitivity studies.

## Project Tips
- Compare homogeneous vs heterogeneous results for pressure buildup and plume footprint.  
- Use the radial plots as a storage-performance indicator (plume radius and vertical distribution).  
- Document that the fault and heterogeneity are synthetic illustrations of model sensitivity.
