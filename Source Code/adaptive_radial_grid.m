function info = adaptive_radial_grid(model, settings)
% Determine shell count, geometry monitor, normalized CDF and radial nodes.
bd = model.boundaries;
R = settings.referenceRadiusM;
nphysical = model.layerCount;
Hmax = max(bd{1}-bd{end});
zmin = min(bd{end});
zmax = max(bd{1});
assert(Hmax > 0 && zmax > zmin,'The source must have positive radial thickness.');
targetThickness = min(settings.referenceStepKm*1000,Hmax/nphysical);

slopes = cell(size(bd));
Smax = 0;
for j = 1:numel(bd)
    surface = reshape(bd{j},model.grid.nlon,model.grid.nlat).';
    slope = interface_slope(surface,model.grid,R);
    Smax = max(Smax,max(slope(:)));
    slopes{j} = slope(:);
end

complexityFactor = sqrt(1+(Smax/settings.targetSlope)^2);
baselineCount = Hmax/targetThickness;
requested = ceil(baselineCount*complexityFactor);

N = max([10,nphysical,min(requested,3000)]);

if requested>N
    warning('Requested %d shells; using cap %d.',requested,N);
end

z_fine = linspace(zmin,zmax,2000).';
sigma = settings.sigmaKm*1000;
alpha = settings.alphaKm*1000;
baseWeight = radial_geometry_weight(bd,slopes,z_fine,sigma);
W_r = 1+alpha*baseWeight;
CDF = cumtrapz(z_fine,W_r);
CDF = CDF/CDF(end);
[uniqueCDF, indices] = unique(CDF);
zElevation = interp1(uniqueCDF,z_fine(indices),linspace(0,1,N+1).','pchip');
zElevation(1) = zmin;
zElevation(end) = zmax;
zElevation = zElevation(:);
assert(all(diff(zElevation)>0),'Computed shell boundaries are not strictly increasing.');

info = struct('densityAssignment','spherical-volume-overlap-13b', ...
    'N',N,'N0',requested,'Hmax',Hmax,'Smax',Smax,'complexityFactor',complexityFactor, ...
    'zElevation',zElevation,'z',R+zElevation,'zmin',zmin,'zmax',zmax, ...
    'W_r',W_r,'z_fine',z_fine,'CDF',CDF,'sigma',sigma,'alpha',alpha, ...
    'physicalLayerCount',nphysical,'targetThickness',targetThickness, ...
    'requestedCountCapped',requested>N);
end

function slope = interface_slope(surface,grid,R)
dlat = deg2rad(median(abs(diff(grid.latVector))));
dlon = deg2rad(median(abs(diff(grid.lonVector))));
[dhdlon,dhdlat] = gradient(surface,dlon,dlat);
cosLat = cos(deg2rad(grid.latVector));
slope = sqrt((dhdlat/R).^2+(dhdlon./(R.*cosLat)).^2);
end

function weight = radial_geometry_weight(bd,slopes,fine,sigma)
% Evaluate the maximum normalized Gaussian contribution over interfaces/cells.
pairs = zeros(0,2);

for j = 1:numel(bd)
    valid = slopes{j}>0;
    pairs = [pairs;bd{j}(valid),slopes{j}(valid)]; 
end

pairs = unique(pairs,'rows');
weight = zeros(size(fine));

for first = 1:40:numel(fine)
    rows = first:min(first+39,numel(fine));
    for start = 1:5000:size(pairs,1)
        group = start:min(start+4999,size(pairs,1));
        delta = fine(rows)-pairs(group,1).';
        gaussian = 1/(sigma*sqrt(2*pi))*exp(-delta.^2/(2*sigma^2));
        contribution = gaussian.*pairs(group,2).';
        weight(rows) = max(weight(rows),max(contribution,[],2));
    end
end

end
