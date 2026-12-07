function model = read_layer_model(modelInput, R)
% Read ordered interfaces and density layers on a complete global grid.
boundaryFiles = resolve_files(modelInput.folder, modelInput.boundaryFiles, 'rmap-bd');
densityFiles = resolve_files(modelInput.folder, modelInput.densityFiles, 'rmap-ro');

if isempty(modelInput.densityFiles) && numel(densityFiles)==numel(boundaryFiles)
    densityFiles(end) = [];
end
nphysical = numel(densityFiles);
assert(nphysical >= 1 && numel(boundaryFiles) == nphysical+1, ...
    'There must be one more boundary file than density files.');

boundaryScale = unit_scale(modelInput.boundaryUnit, {'m','km'}, [1,1000]);
densityScale = unit_scale(modelInput.densityUnit, {'kg/m3','g/cm3'}, [1,1000]);
boundaryType = validatestring(modelInput.boundaryType, {'height','depth','radius'});
densityMode = validatestring(modelInput.densityMode, ...
    {'reference-minus-density','density-minus-reference','as-is'});
if ~strcmp(densityMode,'as-is')
    validateattributes(modelInput.referenceDensity, {'numeric'}, {'scalar','real','finite'});
end

[coordinates, firstValue] = read_map(boundaryFiles{1});
grid = define_grid(coordinates);
bd = cell(1, nphysical+1);
bd{1} = convert_boundary(firstValue, boundaryScale, boundaryType, R);
for j = 2:nphysical+1
    value = aligned_values(boundaryFiles{j}, coordinates);
    bd{j} = convert_boundary(value, boundaryScale, boundaryType, R);
end
rho = cell(1,nphysical);
for j = 1:nphysical
    value = aligned_values(densityFiles{j}, coordinates) * densityScale;
    switch densityMode
        case 'reference-minus-density'
            value = modelInput.referenceDensity * densityScale - value;
        case 'density-minus-reference'
            value = value - modelInput.referenceDensity * densityScale;
    end
    assert(all(bd{j} >= bd{j+1}), ...
        'Boundary files %s and %s cross at one or more grid points.', ...
        boundaryFiles{j}, boundaryFiles{j+1});
    rho{j} = value;
end
assert(all(R+bd{end}>0), 'Every source radius must be positive.');
model = struct('boundaries',{bd},'densityContrast',{rho}, ...
    'grid',grid,'layerCount',nphysical,'boundaryFiles',{boundaryFiles}, ...
    'densityFiles',{densityFiles});
end

function files = resolve_files(folder, specification, prefix)
if isempty(specification)
    listing = dir(fullfile(folder, [prefix,'*.txt']));
    numbers = [];
    names = {};
    for j = 1:numel(listing)
        token = regexp(listing(j).name, ['^',prefix,'([0-9]+)\.txt$'], 'tokens', 'once');
        if ~isempty(token)
            numbers(end+1) = str2double(token{1}); 
            names{end+1} = fullfile(listing(j).folder, listing(j).name); 
        end
    end
    [numbers, order] = sort(numbers);
    assert(~isempty(numbers) && isequal(numbers,1:numel(numbers)), ...
        'Cannot find a continuous sequence of numbered %s TXT files starting at 1.',prefix);
    files = names(order);
else
    files = cellstr(string(specification(:))).';
    for j = 1:numel(files)
        name = files{j};
        if isempty(regexp(name,'^(?:[A-Za-z]:|[/\\])','once'))
            name = fullfile(folder,name);
        end
        assert(isfile(name),'Input file not found: %s',name);
        files{j} = name;
    end
end
end

function [coordinates, value] = read_map(filename)
data = readmatrix(filename,'FileType','text');
assert(size(data,2)==3 && ~isempty(data) && all(isfinite(data),'all'), ...
    'Expected three finite numeric columns [longitude latitude value]: %s',filename);
data(:,1) = mod(data(:,1)+180,360)-180;
data = sortrows(data,[-2,1]); % latitude descending, longitude fastest
coordinates = data(:,1:2);
value = data(:,3);
end

function value = aligned_values(filename, coordinates)
[actualCoordinates, value] = read_map(filename);
assert(isequal(size(actualCoordinates),size(coordinates)) && ...
    all(abs(actualCoordinates-coordinates)<1e-8,'all'), ...
    'Grid coordinates do not match the first boundary: %s',filename);
end

function grid = define_grid(coordinates)
lon = unique(coordinates(:,1),'stable').';
lat = unique(coordinates(:,2),'stable');
nlon = numel(lon);
nlat = numel(lat);
assert(nlat>=2 && nlon>=4 && mod(nlon,2)==0, ...
    'The inherited global FFT formulation requires an even longitude count and at least two latitude rows.');
dlat = 180/nlat;
dlon = 360/nlon;
expectedLat = (90-dlat/2:-dlat:-90+dlat/2).';
expectedLon = lon(1)+(0:nlon-1)*dlon;
assert(numel(coordinates(:,1))==nlat*nlon && ...
    all(abs(lat-expectedLat)<1e-8) && all(abs(lon-expectedLon)<1e-8), ...
    'Input must be an equally spaced global grid with cell-centred latitudes (no duplicated endpoints or poles).');
[x,y] = meshgrid(lon,lat);
assert(all(abs(coordinates-[reshape(x.',[],1),reshape(y.',[],1)])<1e-8,'all'), ...
    'Grid contains missing or duplicated locations.');
grid = struct('latitude',coordinates(:,2),'longitude',coordinates(:,1), ...
    'latVector',lat,'lonVector',lon,'nlat',nlat,'nlon',nlon,'dlat',dlat,'dlon',dlon);
end

function value = convert_boundary(value, scale, kind, R)
value = value*scale;
switch kind
    case 'depth'
        value = -value;
    case 'radius'
        value = value-R;
end
end

function scale = unit_scale(unit, choices, scales)
unit = validatestring(unit,choices);
scale = scales(strcmp(unit,choices));
end
