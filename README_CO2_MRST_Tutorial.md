# CO2 Geological Storage – Single-Well Box Model (MRST Tutorial)

## Installation

1. Download the latest MRST release from:  
   https://www.sintef.no/projectweb/mrst/download/  
   (or clone https://github.com/SINTEF-AppliedCompSci/MRST)

2. Extract the archive.

3. In MATLAB, change directory to the folder containing `startup.m` and run:
   ```matlab
   startup
   ```

4. Load the CO2 module and verify:
   ```matlab
   mrstModule add co2lab
   mrstExamples('co2lab')
   ```

## Running the Tutorial

1. Place `CO2_Storage_Box_Model_Tutorial.m` in a working folder.
2. Ensure MRST is initialised (`startup`).
3. Open and run the script in MATLAB.
4. Adjust parameters in Section 2 according to your assigned storage site literature.

## Project Notes

- This is a screening-level homogeneous box model.
- Document the source of every parameter (literature / calculated / assumed).
- Perform one-at-a-time sensitivity on at least 5 parameters.
- Produce the required plots: injection history, pressure response, plume snapshots, sensitivity comparison, and grid-resolution check.
- Discuss limitations of the simplified model.

## Useful Commands

```matlab
plotToolbar(G, states)          % Interactive exploration of results
mrstExamples('co2lab')          % Official CO2 examples
```

For questions about MRST, see the official forum or documentation at www.mrst.no.
