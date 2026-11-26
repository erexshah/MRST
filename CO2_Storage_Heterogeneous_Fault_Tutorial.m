%% ========================================================================
% Advanced CO2 Storage Box Model: Heterogeneous Reservoir + Fault
% + Radial (z vs r) Plume Visualisation
% ========================================================================
%
% Extensions of the basic single-well box model:
% 1. Random heterogeneous permeability and porosity fields
%    (using MRST's gaussianField for spatially correlated realisations)
% 2. Sealing fault implemented as a low-permeability vertical plane
% 3. Additional visualisation of plume growth in cylindrical coordinates
%    (radial distance r from the injector vs depth z)
%
% Suitable for sensitivity studies on heterogeneity and structural features
% in the CHEN60471 project.
%
% Requires: co2lab, ad-core, ad-props, ad-blackoil, mrst-gui
% (and the 'upscaling' or core functions that provide gaussianField)
%
% ========================================================================

clear; clc; close all;

mrstModule add co2lab ad-core ad-props ad-blackoil mrst-gui;

%% 1. MODEL PARAMETERS
% ------------------------------------------------------------------------
Lx = 2000; Ly = 2000; Lz = 100;
depth_top = 1500;
nx = 50; ny = 50; nz = 15;          % slightly finer for heterogeneity

% Mean rock properties
perm_mean = 100 * milli * darcy;
poro_mean = 0.25;

% Heterogeneity controls
filterSize = [11, 11, 5];           % filter size for gaussianField (odd integers)
perm_std_factor = 1.2;              % controls range of log-permeability
poro_std = 0.04;                    % std for porosity

% Fault parameters
fault_I = round(nx * 0.65);         % fault at this I-index (vertical plane)
fault_perm_multiplier = 0.001;      % sealing strength (1 = no fault, 0 = perfect seal)

% Fluid & injection (same as basic tutorial)
T_ref = 60 + 273.15;
P_ref = 150 * barsa;
inj_rate_mass = 0.5 * mega * 1e3 / year;
inj_time = 5 * year;
post_time = 5 * year;
srw = 0.2; srg = 0.2; n_kr = 2;
pe = 5 * kilo * Pascal;

%% 2. GRID
% ------------------------------------------------------------------------
G = cartGrid([nx, ny, nz], [Lx, Ly, Lz]);
G.nodes.coords(:,3) = G.nodes.coords(:,3) + depth_top;
G = computeGeometry(G);

%% 3. HETEROGENEOUS ROCK PROPERTIES
% ------------------------------------------------------------------------
fprintf('Generating heterogeneous rock fields...\n');

% Porosity field (Gaussian, clipped)
% Correct MRST signature: gaussianField(cartDims, [min max], filterSize, std)
poro = gaussianField(G.cartDims, [poro_mean - 2*poro_std, poro_mean + 2*poro_std], ...
                     filterSize, poro_std);
poro = max(0.08, min(0.40, poro(:)));   % physical bounds

% Permeability field (log-normal)
logK_range = [log(perm_mean/milli/darcy) - 1.2, log(perm_mean/milli/darcy) + 1.2];
logK = gaussianField(G.cartDims, logK_range, filterSize, 1.0);
perm = exp(logK(:)) * milli * darcy;
perm = max(1*milli*darcy, min(2000*milli*darcy, perm));

% Optional mild correlation between poro and perm (Kozeny-Carman style)
% perm = perm .* (poro ./ poro_mean).^3;   % uncomment if desired

rock = makeRock(G, perm, poro);

%% 4. ADD SEALING FAULT
% ------------------------------------------------------------------------
% Simple approach: reduce permeability in a vertical plane of cells
% (more advanced: modify face transmissibilities after computeTrans)
[I, J, K] = gridLogicalIndices(G);
fault_cells = (I == fault_I);
rock.perm(fault_cells, :) = rock.perm(fault_cells, :) * fault_perm_multiplier;

% Visualise rock properties and fault
figure;
subplot(1,2,1);
plotCellData(G, log10(rock.perm(:,1)/milli/darcy));
view(3); axis tight; colorbar; title('log10(Permeability [mD]) + Fault');
subplot(1,2,2);
plotCellData(G, rock.poro);
view(3); axis tight; colorbar; title('Porosity');

%% 5. FLUID MODEL (identical to basic tutorial)
% ------------------------------------------------------------------------
co2 = CO2props();
rho_co2 = co2.rho(P_ref, T_ref);
mu_co2  = co2.mu(P_ref, T_ref) * Pascal * second;

rho_brine = 1020 * kilogram / meter^3;
mu_brine  = 0.8 * centi * poise;
c_brine = 4.5e-5 / barsa;
c_co2   = co2.rhoDP(P_ref, T_ref) / rho_co2;
c_rock  = 4.35e-5 / barsa;

fluid = initSimpleADIFluid('phases', 'WG', ...
                           'mu',  [mu_brine, mu_co2], ...
                           'rho', [rho_brine, rho_co2], ...
                           'pRef', P_ref, ...
                           'c',   [c_brine, c_co2], ...
                           'cR',  c_rock, ...
                           'n',   [n_kr, n_kr]);

fluid.krW = @(s) fluid.krW(max((s - srw)/(1 - srw), 0));
fluid.krG = @(s) fluid.krG(max((s - srg)/(1 - srg), 0));
pc_func = @(sw) pe * max(sw, 1e-5).^(-0.5);
fluid.pcWG = @(sg) pc_func(max((1 - sg - srw)/(1 - srw), 1e-5));

%% 6. INITIAL STATE
% ------------------------------------------------------------------------
gravity on; g = gravity;
initState.pressure = rho_brine * g(3) * G.cells.centroids(:,3);
initState.s = repmat([1, 0], G.cells.num, 1);
initState.sGmax = initState.s(:,2);

%% 7. WELL
% ------------------------------------------------------------------------
Iwell = round(nx/2); Jwell = round(ny/2); Kwell = nz;
wc = sub2ind(G.cartDims, Iwell, Jwell, Kwell);
inj_rate_vol = inj_rate_mass / rho_co2;

W = addWell([], G, rock, wc, ...
    'Type', 'rate', 'Val', inj_rate_vol, ...
    'Radius', 0.1, 'comp_i', [0 1], ...
    'name', 'Injector', ...
    'refDepth', G.cells.centroids(wc,3));

%% 8. BOUNDARY CONDITIONS (open lateral)
% ------------------------------------------------------------------------
bc = [];
vface = (G.faces.normals(:,3) == 0);
bface = (prod(G.faces.neighbors, 2) == 0);
bc_faces = find(vface & bface);
bc_cells = sum(G.faces.neighbors(bc_faces,:), 2);
p_bc = initState.pressure(bc_cells);
bc = addBC(bc, bc_faces, 'pressure', p_bc, 'sat', [1 0]);

%% 9. SCHEDULE
% ------------------------------------------------------------------------
schedule.control(1) = struct('W', W, 'bc', bc);
schedule.control(2) = schedule.control(1);
schedule.control(2).W.val = 0;

dT_inj  = rampupTimesteps(inj_time, 30*day, 8);
dT_post = rampupTimesteps(post_time, 90*day, 5);
schedule.step.val = [dT_inj; dT_post];
schedule.step.control = [ones(numel(dT_inj),1); 2*ones(numel(dT_post),1)];

%% 10. SIMULATION
% ------------------------------------------------------------------------
fprintf('Running heterogeneous + fault simulation...\n');
model = TwoPhaseWaterGasModel(G, rock, fluid, 0, 0);
[wellSol, states] = simulateScheduleAD(initState, model, schedule);

%% 11. STANDARD VISUALISATIONS
% ------------------------------------------------------------------------
plotToolbar(G, states, 'field', 's:2');
title('CO2 Saturation – Heterogeneous + Fault');

time = cumsum(schedule.step.val) / year;

% Cumulative mass (vectorized & safe)
dt_vec  = schedule.step.val;
q_vec   = cellfun(@(w) w(1).qGs, wellSol);
cumMass = cumsum(q_vec .* dt_vec) * rho_co2;

figure;
subplot(2,1,1);
plot(time, cumMass/1e9, 'LineWidth', 1.5);
xlabel('Time [years]'); ylabel('Cumulative mass [Mt]');
title('Injection History'); grid on;

subplot(2,1,2);
p_well = cellfun(@(s) s.pressure(wc)/barsa, states);
plot(time, p_well, 'LineWidth', 1.5);
xlabel('Time [years]'); ylabel('Well pressure [bar]');
title('Pressure Response'); grid on;

%% 12. RADIAL (z vs r) PLUME VISUALISATION
% ------------------------------------------------------------------------
% Compute radial distance from the injector for every cell
well_pos = G.cells.centroids(wc, 1:2);
r = sqrt( (G.cells.centroids(:,1) - well_pos(1)).^2 + ...
          (G.cells.centroids(:,2) - well_pos(2)).^2 );
z = G.cells.centroids(:,3);

% Select a few representative times
times_plot = [1, 3, 5, 10];
figure('Name', 'Radial Plume Evolution', 'Position', [100 100 1000 700]);

for k = 1:numel(times_plot)
    [~, idx] = min(abs(time - times_plot(k)));
    sG = states{idx}.s(:,2);
    
    subplot(2,2,k);
    % Scatter plot: r vs z, coloured by CO2 saturation
    scatter(r, z, 20, sG, 'filled');
    xlabel('Radial distance r from injector [m]');
    ylabel('Depth z [m]');
    title(sprintf('Plume at t = %.1f years', time(idx)));
    colorbar; caxis([0 0.7]);
    axis tight; set(gca, 'YDir', 'reverse');   % depth increases downward
    grid on;
end

% Optional: binned average saturation (cleaner radial profile)
figure('Name', 'Binned Radial Profiles');
r_bins = 0:50:1000;          % bin edges
r_centers = r_bins(1:end-1) + 25;

for k = 1:numel(times_plot)
    [~, idx] = min(abs(time - times_plot(k)));
    sG = states{idx}.s(:,2);
    
    % Robust binning that always returns the correct number of points
    [counts, ~, bin] = histcounts(r, r_bins);
    avg_s = nan(numel(r_centers), 1);
    for b = 1:numel(r_centers)
        mask = (bin == b);
        if any(mask)
            avg_s(b) = mean(sG(mask));
        end
    end
    
    plot(r_centers, avg_s, 'LineWidth', 1.5, ...
         'DisplayName', sprintf('t = %.1f yr', time(idx)));
    hold on;
end
xlabel('Radial distance [m]'); ylabel('Average CO2 saturation');
title('Radially-averaged plume growth');
legend('Location', 'best'); grid on;

%% 12b. RADIAL (r–z) PLUME MIGRATION ANIMATION
% ------------------------------------------------------------------------
fprintf('Creating r–z plume animation...\n');

% Choose which timesteps to animate (every Nth step to keep it responsive)
anim_step = 2;                     % animate every 2nd timestep
anim_idx  = 1:anim_step:numel(states);

fig_anim = figure('Name', 'r–z Plume Migration Animation', ...
                  'Position', [150 150 700 500]);

% Pre-create scatter object for fast updates
hsc = scatter(r, z, 18, states{1}.s(:,2), 'filled');
xlabel('Radial distance r from injector [m]');
ylabel('Depth z [m]');
title('CO_{2} plume evolution (r–z)');
colorbar; caxis([0 0.7]);
axis tight; 
set(gca, 'YDir', 'reverse');   % depth increases downward
grid on;
colormap(jet);

% Optional: write video (uncomment the three lines below + the writeVideo call)
% v = VideoWriter('CO2_plume_rz.mp4', 'MPEG-4');
% v.FrameRate = 8;
% open(v);

for k = 1:numel(anim_idx)
    idx = anim_idx(k);
    sG  = states{idx}.s(:,2);
    
    set(hsc, 'CData', sG);
    title(sprintf('CO_{2} plume (r–z)   t = %.2f years', time(idx)));
    drawnow;
    
    % writeVideo(v, getframe(fig_anim));   % uncomment to save video
    pause(0.05);                           % small pause for live animation
end

% if exist('v','var'), close(v); end

fprintf('r–z animation finished.\n');

%% 13. NOTES
% ------------------------------------------------------------------------
% - Change fault_perm_multiplier or fault_I to study fault impact.
% - Increase filterSize values for longer correlation lengths.
% - The radial plots and animation show buoyancy-driven upward migration
%   and lateral spreading.
% - Compare against the homogeneous case to quantify the effect of
%   heterogeneity and the fault on plume shape, pressure, and storage efficiency.
%
% Limitations remain the same as the basic box model (no dissolution, 
% simplified fluids, Cartesian geometry, etc.).

fprintf('Advanced tutorial finished.\n');
