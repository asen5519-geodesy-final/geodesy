function fig = plotSpatialScatter(latDEG, lonDEG, C, sz, title_str, opts)
% plotSpatialScatter Plots discrete point data on a global or regional worldmap.
% Adapted from HW6
arguments
    latDEG (:,1) double
    lonDEG (:,1) double
    C double = []
    sz double = 25
    title_str (1,1) string = ""
    opts.CLim double = []
    opts.ColorbarLabel (1,1) string = ""
    opts.LatLim (1,2) double = [-90, 90]
    opts.LonLim (1,2) double = [-180, 180]
    opts.BorderLatLon double = []
    opts.Colormap double = jet(600)
end

persistent coastlat coastlon
if isempty(coastlat)
    cData = load('coastlines.mat', 'coastlat', 'coastlon');
    coastlat = cData.coastlat;
    coastlon = cData.coastlon;
end

lonDEG = wrapTo180(lonDEG);

fig = figure('Color', 'w', 'Position', [100, 100, 1000, 650]);
if isequal(opts.LatLim, [-90, 90]) && isequal(opts.LonLim, [-180, 180])
    worldmap('world');
else
    worldmap(opts.LatLim, opts.LonLim);
end
hold on;

% Plot coastlines and optional state/basin border underneath stations
geoshow(coastlat, coastlon, 'DisplayType', 'line', 'Color', [0.3 0.3 0.3], 'LineWidth', 0.8);
if ~isempty(opts.BorderLatLon)
    geoshow(opts.BorderLatLon(:,1), wrapTo180(opts.BorderLatLon(:,2)), ...
        'DisplayType', 'line', 'Color', 'k', 'LineWidth', 1.6);
end

% Plot scatter markers
if isempty(C)
    scatterm(latDEG, lonDEG, sz, 'filled', ...
        'MarkerFaceColor', [0.85 0.33 0.10], ...
        'MarkerEdgeColor', [0.2 0.2 0.2], 'LineWidth', 0.3);
else
    scatterm(latDEG, lonDEG, sz, C(:), 'filled', ...
        'MarkerEdgeColor', [0.2 0.2 0.2], 'LineWidth', 0.3);
    colormap(opts.Colormap);
    cb = colorbar;
    set(cb, 'FontSize', 12, 'FontWeight', 'bold');
    if strlength(opts.ColorbarLabel) > 0
        cb.Label.String = opts.ColorbarLabel;
    end
    if ~isempty(opts.CLim)
        clim(opts.CLim);
    end
end

setm(gca, 'MLabelParallel', 'south');
set(gca, 'FontSize', 14, 'FontWeight', 'bold');
setm(gca, 'FontSize', 14, 'FontWeight', 'bold');
tightmap;

if strlength(title_str) > 0
    title(title_str, 'FontSize', 15, 'FontWeight', 'bold');
end
end