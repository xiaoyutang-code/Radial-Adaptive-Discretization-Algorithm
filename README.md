This code is for the paper **"A Radially Adaptive Discretization Algorithm for Efficient and Accurate Gravity Forward Modeling in Spherical Coordinates"**. It implements a spherical harmonic gravity forward modeling method that combines adaptive radial discretization with radial volume-weighted density assignment. The method calculates gravitational potential, gravity disturbances, and vertical gravity gradients from mass models with irregular boundaries and laterally and radially varying density. A detailed description is provided below.

## Operating System and Software

- Windows 10/11
- MATLAB (tested with R2024a)

## File Format Requirements

For a model containing `N_rho` physical density layers, `N_rho + 1` boundary files and `N_rho` density files are required. Each input file is a `.txt` file containing three numeric columns without a header:

| Column | Boundary file | Density file |
| --- | --- | --- |
| 1 | Longitude (degrees) | Longitude (degrees) |
| 2 | Latitude (degrees) | Latitude (degrees) |
| 3 | Boundary elevation, depth, or geocentric radius | Density or density contrast |

All files must use the same complete, regular global longitude–latitude grid, with an even number of longitude columns and cell-centered latitudes. For example, a 1° × 1° grid spans longitudes from −179.5° to 179.5° and latitudes from −89.5° to 89.5°. Grid points must not be duplicated or omitted. Boundary and density files must be ordered from top to bottom; each density layer lies between two adjacent physical boundaries.

Number the boundary files as `rmap-bd1.txt`, `rmap-bd2.txt`, ..., and the density files as `rmap-ro1.txt`, `rmap-ro2.txt`, .... The program automatically detects the number of input layers. An additional density file below the deepest boundary is excluded if its lower boundary is not supplied. Alternatively, the file names can be specified explicitly in `main.m`.

The `Data` folder contains a CRUST1.0 example with nine boundary files and eight density files. Its boundary elevations are expressed in kilometers and densities in g/cm³.

## Code Description

All MATLAB source files are provided in the `Source Code` folder.

| File | Description |
| --- | --- |
| `main.m` | Main program for data input, parameter settings, forward modeling, and visualization of the results. |
| `read_layer_model.m` | Reads the boundary and density files, aligns their geographic coordinates, identifies the original density layers, and converts the input units. |
| `adaptive_radial_grid.m` | Computes the interface slopes and total number of computational shells, constructs the radial weighting function, and generates non-uniform radial nodes using inverse cumulative-weight mapping. |
| `radial_volume_density.m` | Assigns an equivalent density contrast to each computational shell using the local spherical volume fractions of all intersected density layers. |
| `radial_power_difference.m` | Evaluates differences between normalized radial powers in a numerically stable manner for volume weighting and analytical radial integration. |
| `adaptive_forward.m` | Performs shell-wise spherical harmonic analysis and radial integration, accumulates the spherical harmonic potential coefficients, and calls the synthesis function. |
| `legendre.m` | Organizes fully normalized associated Legendre functions by spherical harmonic degree and order. |
| `plmbar.m` | Evaluates the associated Legendre functions using recurrence relations. |
| `synthesis_slice.m` | Synthesizes the gravitational potential, gravity disturbances, and vertical gravity gradients from the accumulated spherical harmonic coefficients. |

## How to Use

1. Download the `Source Code` and `Data` folders and retain their directory structure.
2. Open `main.m` in MATLAB. In the data input section, set the data directory. For the supplied CRUST1.0 example, use:

   ```matlab
   modelInput.folder = fullfile(programFolder, '..', 'Data');
   modelInput.boundaryFiles = [];
   modelInput.densityFiles  = [];
   ```

3. Set the boundary type (`'height'`, `'depth'`, or `'radius'`), boundary unit (`'m'` or `'km'`), and density unit (`'kg/m3'` or `'g/cm3'`). For the CRUST1.0 example, the default density contrast is the reference density (2.67 g/cm³) minus the input density. For precomputed density contrasts or actual density values, set `modelInput.densityMode = 'as-is'`. The opposite density-contrast convention is available as `'density-minus-reference'`.
4. Specify the forward modeling parameters in the parameter input section:

   | Parameter | Default value | Description |
   | --- | --- | --- |
   | `settings.nmax` | `[]` (180 for the supplied 1° grid) | Maximum spherical harmonic degree; leave empty for automatic selection based on grid resolution. |
   | `settings.observationHeightKm` | 100 km | Observation height above the reference sphere. The observation sphere must enclose the entire source model. |
   | `settings.alphaKm` | 5 km | Controls the strength of geometry-dependent radial redistribution. |
   | `settings.sigmaKm` | 3 km | Controls the radial influence range of the interface-dependent weighting function. |
   | `settings.targetSlope` | 0.05 | Characteristic interface slope controlling the total shell count; a smaller value generally produces more shells. |
   | `settings.referenceStepKm` | 10 km | Prescribed reference radial step used to determine the baseline shell count. |

5. Run `main.m`. The program automatically generates the adaptive radial grid, performs volume-weighted density assignment, and calculates the gravitational field. No manual selection of the computational shell boundaries is required.

## Output

After the calculation is completed, the program displays maps of gravity disturbances and vertical gravity gradients, together with their minimum, maximum, mean, standard deviation, and root-mean-square values in the MATLAB Command Window. The adaptive shell count, maximum interface slope, shell thickness range, and computation time are also reported.

The computed results are retained in the MATLAB workspace:

- `gravity_mGal`: gravity disturbances (mGal).
- `gradient_E`: vertical gravity gradients (E, or Eötvös units).
- `gravityPotential`: gravitational potential (m²/s²).
- `result.Cnm` and `result.Snm`: accumulated spherical harmonic potential coefficients.
- `result.layerInfo`: adaptive shell boundaries, radial weights, and related discretization information.

For other mass models, replace the input files and update the data and parameter settings in `main.m`. The computational procedure is independent of the number of original density layers.
