%% DELIVERY ROUTE OPTIMIZER  -  Capstone Project 1
% Optimizing Delivery Routes for a Food Delivery Service
% (Optimization and Data Analysis)
%
% Group members: 
% JANET JUMA -676094 
% MILAN NJAGE -676180
% JOY MWANIKI - 676432
% ISAAC MWANGI - 676296
%
% WHAT THIS SCRIPT DOES
%   1. Acquires delivery data (synthetic, Nairobi area) and cleans it.
%   2. Builds a distance matrix from coordinates (Haversine formula).
%   3. Adds a time-dependent traffic model (rush-hour congestion near the CBD).
%   4. Builds a cost matrix (time cost + distance cost).
%   5. Finds a route with Nearest Neighbor, then improves it with
%      Simulated Annealing (2-opt reversal and swap moves).
%   6. Visualizes the route and compares it with baselines.
%
% The core reusable function is optimizeRoute(C, cfg) near the bottom:
%   input : cost matrix C (depot = row/col 1)
%   output: optimized route as a vector of indices, starting and ending at 1.

clear; clc; close all;
rng(42);                       % fixed seed so results are reproducible

%% 1. CONFIGURATION  (change these to experiment)
cfg.nStops        = 15;        % number of customer orders
cfg.departHour    = 17.0;      % depot departure time, 24h clock (17.0 = 5 pm rush hour)
cfg.avgSpeedKmh   = 35;        % free-flow average speed
cfg.roadFactor    = 1.3;       % road distance / straight-line distance
cfg.costPerKm     = 25;        % fuel + wear, KES per km
cfg.costPerMin    = 8;         % rider wage, KES per minute
cfg.serviceMin    = 3;         % minutes spent at each customer
cfg.saIterations  = 30000;     % simulated annealing iterations per run
cfg.saRuns        = 5;         % independent SA runs (best one is kept)
cfg.saT0Fraction  = 0.05;      % start temp as fraction of starting route cost
cfg.saTEndFraction= 1e-4;      % end temp as fraction of start temp
cfg.cbd           = [-1.2864, 36.8172];   % [lat lon] of the congestion centre

%% 2. DATA ACQUISITION
raw = generateDeliveryData(cfg.nStops);
fprintf('Raw data: %d rows (1 depot + orders)\n', height(raw));

%% 3. DATA PREPROCESSING
[data, report] = cleanDeliveryData(raw);
fprintf('Cleaning removed: %d missing, %d out-of-range, %d duplicate rows\n', ...
        report.missing, report.outOfRange, report.duplicates);
fprintf('Clean data: %d rows (%d deliveries)\n\n', height(data), height(data)-1);

lat = data.Lat;  lon = data.Lon;
n   = numel(lat);              % includes depot at index 1

%% 4. DISTANCE MATRIX
D = haversineMatrix(lat, lon) * cfg.roadFactor;     % road distance, km

%% 5. TRAFFIC-AWARE TIME AND COST MATRICES
[C, T] = buildCostMatrix(D, lat, lon, cfg.departHour, cfg);   % cost (KES), time (min)
[Cfree, Tfree] = buildCostMatrix(D, lat, lon, 12.0, cfg);     % off-peak (noon) for comparison

%% 6. OPTIMIZATION
% 6a. Baseline: random routes
nRand = 2000;
randCosts = zeros(nRand,1);
for k = 1:nRand
    r = [1, 1 + randperm(n-1), 1];
    randCosts(k) = tourCost(r, C);
end
randomMean = mean(randCosts);

% 6b. Nearest Neighbor
tic;
routeNN = nearestNeighbor(C);
timeNN  = toc;
costNN  = tourCost(routeNN, C);

% 6c. Simulated Annealing (starts from the NN route)
tic;
[routeSA, costSA, histSA] = optimizeRoute(C, cfg);
timeSA = toc;

%% 7. RESULTS
resNN = routeSummary(routeNN, D, T, C, cfg.serviceMin);
resSA = routeSummary(routeSA, D, T, C, cfg.serviceMin);

fprintf('=========== RESULTS (departure %.1f h) ===========\n', cfg.departHour);
fprintf('%-22s %10s %10s %12s\n', 'Method', 'Dist (km)', 'Time (min)', 'Cost (KES)');
fprintf('%-22s %10s %10s %12.0f\n', 'Random (mean of 2000)', '-', '-', randomMean);
fprintf('%-22s %10.1f %10.1f %12.0f   (%.3fs)\n', 'Nearest Neighbor', ...
        resNN.dist, resNN.totalMin, resNN.cost, timeNN);
fprintf('%-22s %10.1f %10.1f %12.0f   (%.3fs)\n', 'Simulated Annealing', ...
        resSA.dist, resSA.totalMin, resSA.cost, timeSA);
fprintf('\nImprovement of SA over random : %.1f %%\n', 100*(randomMean-costSA)/randomMean);
fprintf('Improvement of SA over NN     : %.1f %%\n', 100*(costNN-costSA)/costNN);
fprintf('\nOptimized route (stop names):\n  ');
fprintf('%s -> ', data.Name{routeSA(1:end-1)});   %#ok<CCAT>
fprintf('%s\n', data.Name{1});

% Save the route to a CSV
seq = (0:numel(routeSA)-1)';
routeTable = table(seq, data.Name(routeSA), lat(routeSA), lon(routeSA), ...
                   'VariableNames', {'Sequence','Stop','Lat','Lon'});
writetable(routeTable, 'optimized_route.csv');
fprintf('Route saved to optimized_route.csv\n');

%% 8. TRAFFIC SENSITIVITY: same optimized route, different departure hours
hours = 6:0.5:21;
costByHour = zeros(size(hours));
for k = 1:numel(hours)
    Ck = buildCostMatrix(D, lat, lon, hours(k), cfg);
    costByHour(k) = tourCost(routeSA, Ck);
end
% Re-optimizing for the rush hour vs reusing the noon-optimized route
routeOffPeak = optimizeRoute(Cfree, cfg);
costOffPeakRouteInRush = tourCost(routeOffPeak, C);
fprintf('\nRoute optimized for noon, driven at %.0f:00 : %.0f KES\n', ...
        cfg.departHour, costOffPeakRouteInRush);
fprintf('Route optimized for %.0f:00 traffic          : %.0f KES\n', ...
        cfg.departHour, costSA);

%% 9. VISUALIZATION
% Figure 1: the optimized route on a coordinate "map"
fig1 = figure('Name','Optimized Delivery Route','Position',[100 100 800 650]);
plotRoute(lat, lon, routeSA, data.Name);
title(sprintf('Optimized route (Simulated Annealing): %.1f km, %.0f min, KES %.0f', ...
      resSA.dist, resSA.totalMin, resSA.cost));

% Figure 2: Nearest Neighbor vs SA side by side
fig2 = figure('Name','NN vs SA','Position',[100 100 1200 500]);
subplot(1,2,1); plotRoute(lat, lon, routeNN, data.Name);
title(sprintf('Nearest Neighbor: KES %.0f', costNN));
subplot(1,2,2); plotRoute(lat, lon, routeSA, data.Name);
title(sprintf('Simulated Annealing: KES %.0f', costSA));

% Figure 3: analysis plots
fig3 = figure('Name','Analysis','Position',[100 100 1200 400]);
subplot(1,3,1);
plot(histSA, 'LineWidth', 1.5); grid on;
xlabel('Iteration'); ylabel('Best cost so far (KES)');
title('SA convergence (best run)');
subplot(1,3,2);
bar([randomMean, costNN, costSA]);
set(gca, 'XTickLabel', {'Random','Nearest Nbr','Sim. Annealing'});
ylabel('Total route cost (KES)'); title('Method comparison'); grid on;
subplot(1,3,3);
plot(hours, costByHour, '-o', 'LineWidth', 1.5); grid on;
xlabel('Departure hour'); ylabel('Route cost (KES)');
title('Traffic sensitivity of the optimized route');

saveas(fig1, 'fig1_optimized_route.png');
saveas(fig2, 'fig2_nn_vs_sa.png');
saveas(fig3, 'fig3_analysis.png');
fprintf('Figures saved as PNG files.\n');


%  LOCAL FUNCTIONS  (must stay at the end of the file)

function [route, cost, hist] = optimizeRoute(C, cfg)
% OPTIMIZEROUTE  Find a low-cost delivery tour from a cost matrix.
%   C   : n-by-n cost matrix, node 1 is the depot
%   cfg : struct with saIterations, saRuns, saT0Fraction, saTEndFraction
%   route : 1-by-(n+1) vector, starts and ends at the depot (1)
%   cost  : total cost of that route
%   hist  : best-cost-so-far trace of the best run
    start   = nearestNeighbor(C);
    T0      = cfg.saT0Fraction * tourCost(start, C);
    Tend    = T0 * cfg.saTEndFraction;
    route   = start;
    cost    = tourCost(start, C);
    hist    = cost * ones(cfg.saIterations, 1);
    for k = 1:cfg.saRuns
        [r, c, h] = simulatedAnnealing(start, C, cfg.saIterations, T0, Tend);
        if c < cost
            route = r;  cost = c;  hist = h;
        end
    end
end

function [best, bestCost, hist] = simulatedAnnealing(init, C, iters, T0, Tend)
% Simulated annealing on a tour. Moves: segment reversal (2-opt) and swap.
% Worse solutions are accepted with probability exp(-delta/T), which lets the
% search escape local optima. T is cooled geometrically from T0 to Tend.
    cur = init;   curCost = tourCost(cur, C);
    best = cur;   bestCost = curCost;
    m = numel(cur);                        % tour length incl. depot twice
    alpha = (Tend / T0)^(1 / iters);       % geometric cooling rate
    T = T0;
    hist = zeros(iters, 1);
    for it = 1:iters
        cand = cur;
        i = randi([2, m-2]);               % positions 2..m-1 are customers
        j = randi([i+1, m-1]);
        if rand < 0.7
            cand(i:j) = cand(j:-1:i);      % 2-opt: reverse the segment
        else
            tmp = cand(i); cand(i) = cand(j); cand(j) = tmp;   % swap
        end
        candCost = tourCost(cand, C);
        delta = candCost - curCost;
        if delta < 0 || rand < exp(-delta / T)
            cur = cand;  curCost = candCost;
            if curCost < bestCost
                best = cur;  bestCost = curCost;
            end
        end
        T = T * alpha;
        hist(it) = bestCost;
    end
end

function route = nearestNeighbor(C)
% Greedy construction: always go to the cheapest unvisited stop.
    n = size(C, 1);
    unvisited = 2:n;
    route = 1;
    cur = 1;
    while ~isempty(unvisited)
        [~, k] = min(C(cur, unvisited));
        cur = unvisited(k);
        route(end+1) = cur;                %#ok<AGROW>
        unvisited(k) = [];
    end
    route(end+1) = 1;                      % return to depot
end

function c = tourCost(route, C)
% Sum of edge costs along a route (vector of node indices).
    idx = sub2ind(size(C), route(1:end-1), route(2:end));
    c = sum(C(idx));
end

function data = generateDeliveryData(n)
% Synthetic orders scattered around Nairobi. Depot is index 1.
% A missing value and a duplicate row are injected on purpose so the
% cleaning step has something real to do.
    depot = [-1.2921, 36.8219];
    lat = depot(1) + 0.08*(rand(n,1) - 0.5)*2;
    lon = depot(2) + 0.08*(rand(n,1) - 0.5)*2;
    lat = [depot(1); lat];
    lon = [depot(2); lon];
    names = [{'Depot'}; arrayfun(@(k) sprintf('Order %d', k), (1:n)', ...
                                 'UniformOutput', false)];
    lat(4) = NaN;                          % simulate a failed geocode
    lat(end+1) = lat(6);  lon(end+1) = lon(6);  names{end+1,1} = 'Order dup';
    data = table(names, lat, lon, 'VariableNames', {'Name','Lat','Lon'});
end

function [clean, rep] = cleanDeliveryData(raw)
% Remove missing values, impossible coordinates and duplicate locations.
% The depot (row 1) is always kept in first position.
    rep.missing = 0; rep.outOfRange = 0; rep.duplicates = 0;
    bad = isnan(raw.Lat) | isnan(raw.Lon);
    rep.missing = sum(bad);
    raw = raw(~bad, :);
    bad = abs(raw.Lat) > 90 | abs(raw.Lon) > 180;
    rep.outOfRange = sum(bad);
    raw = raw(~bad, :);
    [~, keep] = unique([raw.Lat, raw.Lon], 'rows', 'stable');
    rep.duplicates = height(raw) - numel(keep);
    clean = raw(sort(keep), :);
end

function D = haversineMatrix(lat, lon)
% Great-circle distance in km between all pairs of points.
    R = 6371;
    phi = lat * pi/180;   lam = lon * pi/180;
    dphi = phi - phi';    dlam = lam - lam';
    a = sin(dphi/2).^2 + (cos(phi) * cos(phi)') .* sin(dlam/2).^2;
    D = 2 * R * asin(min(1, sqrt(a)));
end

function [C, Tmin] = buildCostMatrix(D, lat, lon, hour, cfg)
% Travel time (minutes) and cost (KES) between all pairs, with traffic.
%   Congestion is highest near the CBD and peaks at 8 am and 5 pm.
    dCBD = haversineMatrix([cfg.cbd(1); lat], [cfg.cbd(2); lon]);
    dCBD = dCBD(1, 2:end)';                       % km from CBD to each node
    cong = exp(-(dCBD / 4).^2);                   % 1 at CBD, falls off with distance
    rush = 0.9*exp(-((hour-8)/1.5)^2) + 1.1*exp(-((hour-17)/1.8)^2);
    factor = 1 + rush * (cong + cong') / 2;       % symmetric slow-down factor >= 1
    Tmin = D / cfg.avgSpeedKmh * 60 .* factor;    % minutes
    C = cfg.costPerKm * D + cfg.costPerMin * Tmin;
    C(1:size(C,1)+1:end) = 0;                     % zero diagonal
    Tmin(1:size(Tmin,1)+1:end) = 0;
end

function s = routeSummary(route, D, T, C, serviceMin)
% Totals for one route: distance, driving time, total time incl. service.
    idx = sub2ind(size(D), route(1:end-1), route(2:end));
    s.dist     = sum(D(idx));
    s.driveMin = sum(T(idx));
    s.totalMin = s.driveMin + serviceMin * (numel(route) - 2);
    s.cost     = tourCost(route, C);
end

function plotRoute(lat, lon, route, names)
% Draw stops, arrows along the route, and the visiting order.
    hold on; axis equal; grid on;
    x = lon(route);  y = lat(route);
    quiver(x(1:end-1), y(1:end-1), diff(x), diff(y), 0, ...
           'Color', [0.1 0.35 0.8], 'LineWidth', 1.3, 'MaxHeadSize', 0.3);
    plot(lon(2:end), lat(2:end), 'o', 'MarkerSize', 8, ...
         'MarkerFaceColor', [0.95 0.6 0.1], 'MarkerEdgeColor', 'k');
    plot(lon(1), lat(1), 'p', 'MarkerSize', 16, ...
         'MarkerFaceColor', [0.85 0.1 0.1], 'MarkerEdgeColor', 'k');
    for k = 2:numel(route)-1
        text(x(k) + 0.002, y(k) + 0.002, sprintf('%d', k-1), ...
             'FontWeight', 'bold', 'FontSize', 10);
    end
    xlabel('Longitude'); ylabel('Latitude');
    legend({'Route', 'Delivery stop', sprintf('%s (start/end)', names{1})}, ...
           'Location', 'best');
    hold off;
end