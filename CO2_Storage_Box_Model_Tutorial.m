%% ========================================================================
% CO2 Geological Storage: Single-Well Box Model Tutorial
% Using MATLAB Reservoir Simulation Toolbox (MRST) + co2lab
% ========================================================================
%
% This script provides a step-by-step tutorial for building a simplified
% single-well box reservoir model for CO2 injection into a saline aquifer.
% It is designed as a screening-level model suitable for the CHEN60471
% MSc unit project (Reservoir Characterisation, Single-Well Box Modelling
% and Sensitivity Analysis).
%
% The model is intentionally simplified:
% - Homogeneous box (Cartesian grid)
% - Two-phase water-gas (brine-CO2)
% - Constant or mildly compressible fluid properties
% - Open lateral boundaries (hydrostatic) to minimise artificial pressure
%   buildup from a closed domain
%
% You should adapt the parameters in Section 2 using data extracted from
% your assigned site literature (e.g., Sleipner, Johansen, Ketzin, etc.).
% Clearly distinguish literature values from assumptions in your report.
%
% Required modules: co2lab, ad-core, ad-props, ad-blackoil, mrst-gui
%
% Author: Generated as educational tutorial
% Date: 2026
% ========================================================================

%% 1. INSTALLATION AND SETUP
% ------------------------------------------------------------------------
% 1. Download MRST from: https://www.sintef.no/projectweb/mrst/download/
%    (Latest version recommended, e.g., 2025a / 2026a)
%    Or clone from GitHub: https://github.com/SINTEF-AppliedCompSci/MRST
%
% 2. Extract the zip file to a folder, e.g., C:\mrst or ~/mrst
%
% 3. In MATLAB, navigate to the folder containing startup.m and run:
%       startup
%    (Run this every new MATLAB session, or add it to your startup.m)
%
% 4. Verify installation:
%       mrstExamples
%       mrstModule add co2lab
%       mrstExamples('co2lab')   % lists available CO2 examples
%
% No additional MATLAB toolboxes are required.

clear; clc; close all;

% Load required modules (run after startup.m)
mrstModule add co2lab ad-core ad-props ad-blackoil mrst-gui;

%% 2. DEFINE MODEL PARAMETERS
% ------------------------------------------------------------------------
% --- Domain dimensions (adjust to represent a local sector of your site)
Lx = 2000;          % Length in x [m]
Ly = 2000;          % Length in y [m]
Lz = 100;           % Thickness [m]
depth_top = 1500;   % Depth of top of reservoir [m] (positive downward)

% --- Grid resolution
nx = 40;            % Number of cells in x
ny = 40;            % Number of cells in y
nz = 10;            % Number of cells in z (vertical)

% --- Rock properties (literature or assumption)
perm = 100 * milli * darcy;   % Permeability [m^2]
poro = 0.25;                   % Porosity [-]
% For heterogeneous cases, replace with arrays of size G.cells.num

% --- Fluid / reservoir conditions
T_ref = 60 + 273.15;           % Temperature [K]  (example: 60 °C)
P_ref = 150 * barsa;           % Reference pressure [Pa] ≈ depth * rho * g
salinity = 0.05;               % Optional, for more advanced fluid models

% --- Injection parameters
inj_rate_mass = 0.5 * mega * 1e3 / year;  % Mass rate [kg/s] ≈ 0.5 Mt/year
inj_time = 5 * year;                       % Injection period
post_time = 5 * year;                      % Post-injection migration period

% Residual saturations and relative permeability exponents
srw = 0.2;          % Residual water saturation
srg = 0.2;          % Residual gas (CO2) saturation
n_kr = 2;           % Corey exponent

% Capillary pressure (simple Brooks-Corey style)
pe = 5 * kilo * Pascal;   % Entry pressure

%% 3. CREATE RESERVOIR GRID
% ------------------------------------------------------------------------
fprintf('Creating Cartesian grid...\n');

% Cartesian grid (origin at top)
G = cartGrid([nx, ny, nz], [Lx, Ly, Lz]);

% Shift so that top of reservoir is at depth_top
G.nodes.coords(:,3) = G.nodes.coords(:,3) + depth_top;

% Compute geometry (volumes, centroids, face normals, etc.)
G = computeGeometry(G);

% Visualise grid (optional)
figure; plotGrid(G, 'FaceAlpha', 0.1, 'EdgeAlpha', 0.2);
view(3); axis tight; title('Reservoir Box Grid'); xlabel('x [m]'); ylabel('y [m]'); zlabel('Depth [m]');

%% 4. ASSIGN ROCK PROPERTIES
% ------------------------------------------------------------------------
rock = makeRock(G, perm, poro);

% Optional: add rock compressibility later via fluid.cR

%% 5. FLUID MODEL + RELATIVE PERMEABILITY + CAPILLARY PRESSURE
% ------------------------------------------------------------------------
fprintf('Setting up fluid model...\n');

% CO2 properties from tabulated functions in co2lab
co2 = CO2props();
rho_co2 = co2.rho(P_ref, T_ref);
mu_co2  = co2.mu(P_ref, T_ref) * Pascal * second;

% Brine properties (simple constants; more advanced models exist)
rho_brine = 1020 * kilogram / meter^3;
mu_brine  = 0.8 * centi * poise;

% Compressibilities (small values for nearly incompressible screening model)
c_brine = 4.5e-5 / barsa;
c_co2   = co2.rhoDP(P_ref, T_ref) / rho_co2;   % from table
c_rock  = 4.35e-5 / barsa;

% Create simple two-phase (Water-Gas) fluid object
fluid = initSimpleADIFluid( ...
    'phases', 'WG', ...
    'mu',     [mu_brine, mu_co2], ...
    'rho',    [rho_brine, rho_co2], ...
    'pRef',   P_ref, ...
    'c',      [c_brine, c_co2], ...
    'cR',     c_rock, ...
    'n',      [n_kr, n_kr]);

% Modify relative permeability to include residual saturations
fluid.krW = @(s) fluid.krW(max((s - srw) / (1 - srw), 0));
fluid.krG = @(s) fluid.krG(max((s - srg) / (1 - srg), 0));

% Capillary pressure curve (simple power-law)
pc_func = @(sw) pe * max(sw, 1e-5).^(-0.5);
fluid.pcWG = @(sg) pc_func(max((1 - sg - srw) / (1 - srw), 1e-5));

%% 6. INITIAL CONDITIONS
% ------------------------------------------------------------------------
gravity on;
g = gravity;

% Hydrostatic pressure (assuming constant brine density for simplicity)
initState.pressure = rho_brine * g(3) * G.cells.centroids(:,3);

% Initially fully saturated with brine
initState.s = repmat([1, 0], G.cells.num, 1);

% For hysteresis (optional, if using advanced models)
initState.sGmax = initState.s(:,2);

%% 7. WELL MODEL
% ------------------------------------------------------------------------
fprintf('Setting up injection well...\n');

% Place well in the centre of the bottom layer
I = round(nx/2);
J = round(ny/2);
K = nz;                 % bottom layer
wc = sub2ind(G.cartDims, I, J, K);

% Convert mass rate to volumetric rate at reservoir conditions
inj_rate_vol = inj_rate_mass / rho_co2;   % [m^3/s]

W = addWell([], G, rock, wc, ...
    'Type',     'rate', ...
    'Val',      inj_rate_vol, ...
    'Radius',   0.1, ...
    'comp_i',   [0, 1], ...          % inject pure CO2
    'name',     'Injector', ...
    'refDepth', G.cells.centroids(wc, 3));

%% 8. BOUNDARY CONDITIONS
% ------------------------------------------------------------------------
% Open lateral boundaries with hydrostatic pressure (recommended for box models)
% This reduces artificial pressure buildup compared with closed boundaries.

bc = [];
% Identify vertical (lateral) boundary faces
vface = (G.faces.normals(:,3) == 0);
bface = (prod(G.faces.neighbors, 2) == 0);
bc_faces = find(vface & bface);

% Corresponding cell pressures for hydrostatic BC
bc_cells = sum(G.faces.neighbors(bc_faces,:), 2);
p_bc = initState.pressure(bc_cells);

bc = addBC(bc, bc_faces, 'pressure', p_bc, 'sat', [1, 0]);

% Alternative: closed boundaries (bc = []) for sensitivity on boundary effects

%% 9. SIMULATION SCHEDULE
% ------------------------------------------------------------------------
% Control 1: injection
% Control 2: shut-in (post-injection)

schedule.control(1) = struct('W', W, 'bc', bc);
schedule.control(2) = schedule.control(1);
schedule.control(2).W.val = 0;          % shut-in

% Timesteps (ramp-up recommended for numerical stability)
dT_inj  = rampupTimesteps(inj_time, 30*day, 8);
dT_post = rampupTimesteps(post_time, 90*day, 5);

schedule.step.val     = [dT_inj; dT_post];
schedule.step.control = [ones(numel(dT_inj),1); ...
                         2*ones(numel(dT_post),1)];

%% 10. CREATE MODEL AND RUN SIMULATION
% ------------------------------------------------------------------------
fprintf('Creating model and running simulation...\n');

model = TwoPhaseWaterGasModel(G, rock, fluid, 0, 0);

% Run simulation
[wellSol, states] = simulateScheduleAD(initState, model, schedule);

fprintf('Simulation completed. Number of timesteps: %d\n', numel(states));

%% 11. POST-PROCESSING AND VISUALISATION
% ------------------------------------------------------------------------
% --- Interactive viewer (recommended)
plotToolbar(G, states, 'field', 's:2');  % CO2 saturation
title('CO2 Saturation Evolution (use toolbar to explore)');

% --- Cumulative injected mass and pressure response
time = cumsum(schedule.step.val) / year;

% Approximate cumulative mass from well rates
cumMass = zeros(numel(states),1);
for i = 1:numel(states)
    if i == 1
        dt = schedule.step.val(1);
    else
        dt = schedule.step.val(i);
    end
    q = wellSol{i}(1).qGs;          % surface volume rate of gas
    cumMass(i) = cumMass(max(i-1,1)) + q * dt * rho_co2;
end

figure;
subplot(2,1,1);
plot(time, cumMass / 1e9, 'LineWidth', 1.5);
xlabel('Time [years]'); ylabel('Cumulative injected mass [Mt]');
title('Cumulative CO2 Injected'); grid on;

subplot(2,1,2);
% Pressure at well cell or average pressure
p_well = cellfun(@(s) s.pressure(wc)/barsa, states);
plot(time, p_well, 'LineWidth', 1.5);
xlabel('Time [years]'); ylabel('Pressure at well [bar]');
title('Reservoir Pressure Response'); grid on;

% --- Plume snapshots at selected times
times_to_plot = [1, 3, 5, 8];   % years
figure;
for k = 1:numel(times_to_plot)
    [~, idx] = min(abs(time - times_to_plot(k)));
    subplot(2,2,k);
    plotCellData(G, states{idx}.s(:,2), 'EdgeAlpha', 0.1);
    view(3); axis tight; caxis([0 0.8]); colorbar;
    title(sprintf('CO2 Saturation at t = %.1f years', time(idx)));
end

% --- Top-view plume footprint (example at end of injection)
[~, idx_end_inj] = min(abs(time - inj_time/year));
figure;
plotCellData(G, states{idx_end_inj}.s(:,2));
view(0,90); axis equal tight; colorbar;
title('Top view of CO2 plume at end of injection');

%% 12. NOTES FOR SENSITIVITY ANALYSIS AND PROJECT
% ------------------------------------------------------------------------
% To perform sensitivity analysis:
% 1. Change one parameter at a time in Section 2 (perm, poro, rate, pe, srw, etc.)
% 2. Re-run the script
% 3. Compare pressure buildup, plume radius / footprint, and cumulative mass
%
% Recommended parameters to vary (at least 5):
% - Permeability
% - Porosity
% - Injection rate
% - Residual saturations
% - Capillary entry pressure
% - Boundary condition type (open vs closed)
% - Grid resolution (nx, ny, nz)
%
% Limitations of this box model (discuss in report):
% - Homogeneous properties
% - No structural trapping / topography
% - No dissolution or mineralisation (can be added with more advanced models)
% - Simplified fluid properties (constant density/viscosity)
% - Open boundaries may underestimate pressure buildup
% - Single well, no well interference
%
% For more realistic modelling consider:
% - Heterogeneous permeability fields
% - Real site geometry (imported grids)
% - Vertical equilibrium (VE) models for large-scale migration
% - Dissolution, hysteresis, thermal effects (available in co2lab / co2lab-mit)

fprintf('Tutorial script finished.\n');
fprintf('Use the figures and plotToolbar to analyse plume migration and pressure.\n');
