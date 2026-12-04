function fig = plotSpatialMap(lamRAD, phiRAD, X, title_str, opts)
% plotSpatialMap Plots global or regional gridded data on a worldmap.

arguments
    lamRAD (1,:) double
    phiRAD (1,:) double
    X double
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

[lonN, latN] = meshgrid(rad2deg(lamRAD), rad2deg(phiRAD));

% TODO remove position?
fig = figure('Color', 'w', 'Position', [100, 100, 1100, 600]);
if isequal(opts.LatLim, [-90, 90]) && isequal(opts.LonLim, [-180, 180])
    worldmap('world');
else
    worldmap(opts.LatLim, opts.LonLim);
end

geoshow(latN, lonN, X, 'DisplayType', 'texturemap');
colormap(opts.Colormap);
cb = colorbar;
if strlength(opts.ColorbarLabel) > 0
    cb.Label.String = opts.ColorbarLabel;
end
if ~isempty(opts.CLim)
    clim(opts.CLim);
end

hold on;
geoshow(coastlat, coastlon, 'DisplayType', 'line', 'Color', 'k', 'LineWidth', 0.8);

if ~isempty(opts.BorderLatLon)
    geoshow(opts.BorderLatLon(:,1), wrapTo180(opts.BorderLatLon(:,2)), ...
        'DisplayType', 'line', 'Color', 'k', 'LineWidth', 1.8);
end

setm(gca, 'MLabelParallel', 'south');
set(gca, 'FontSize', 14, 'FontWeight', 'bold');
setm(gca, 'FontSize', 14, 'FontWeight', 'bold');
tightmap;

if strlength(title_str) > 0
    title(title_str, 'FontSize', 15, 'FontWeight', 'bold');
end
end
