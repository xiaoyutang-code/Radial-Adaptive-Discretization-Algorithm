function result = adaptive_forward(modelInput, settings)

% Forward modelling with geometry-adaptive concentric shells and volume weighting.

settings.referenceRadiusM = 6378136.3;
settings.referenceMeanDensity = 5500;
settings.GM = 3986004.415e8;
assert(settings.alphaKm>=0 && settings.sigmaKm>0 && ...
    settings.targetSlope>0 && settings.referenceStepKm>0, ...
    'Invalid adaptive radial discretization parameters.');
timer = tic;
model = read_layer_model(modelInput,settings.referenceRadiusM);
grid = model.grid;
maximumDegree = min(grid.nlat,grid.nlon/2);
if isempty(settings.nmax)
    settings.nmax = maximumDegree;
end
validateattributes(settings.nmax,{'numeric'}, {'scalar','integer','nonnegative','<=',maximumDegree}); 
   
assert(settings.observationHeightKm*1000>max(model.boundaries{1}), 'The observation sphere must enclose the entire source model.');
 
   
info = adaptive_radial_grid(model,settings);
nmax = settings.nmax;
kernel = angular_kernel(grid,nmax);
Cnm = zeros(nmax+1);
Snm = zeros(nmax+1);

fprintf('Grid: %d x %d, degree %d\n',grid.nlat,grid.nlon,nmax);
fprintf('Input physical layers: %d; adaptive shells: %d\n',model.layerCount,info.N);
fprintf('Maximum thickness: %.3f km; maximum slope: %.6f\n',info.Hmax/1000,info.Smax);
fprintf('Shell thickness: %.3f to %.3f m\n',min(diff(info.zElevation)),max(diff(info.zElevation)));

for k = 1:info.N
    bottom = info.zElevation(k);
    top = info.zElevation(k+1);
    rho = radial_volume_density(bottom,top,model.boundaries, ...
        model.densityContrast,settings.referenceRadiusM);
    [c,s] = analyze_shell(rho,grid,nmax,kernel);
    for n = 0:nmax
        zdiff = radial_power_difference(bottom,top,settings.referenceRadiusM,n+3);
        coef = 3/settings.referenceMeanDensity/(2*n+1)/(n+3);
        c(n+1,:) = c(n+1,:)*zdiff*coef;
        s(n+1,:) = s(n+1,:)*zdiff*coef;
    end
    Cnm = Cnm+c;
    Snm = Snm+s;
end

[potential,gravity,gradient] = synthesis_slice(Cnm,Snm,grid,settings);
result = struct('Cnm',Cnm,'Snm',Snm,'layerInfo',info, ...
    'longitude',grid.longitude,'latitude',grid.latitude,'grid',grid, ...
    'settings',settings,'R',settings.referenceRadiusM,'nz',info.N, ...
    'gravityPotential',potential, ...
    'gravityAttraction',gravity,'gravityGradient',gradient, ...
    'gravityAttraction_mGal',gravity*1e5,'gravityGradient_Eotvos',gradient*1e9, ...
    'runtimeSeconds',toc(timer));
print_field('Gravity disturbance (mGal)',result.gravityAttraction_mGal);
print_field('Vertical gravity gradient (E)',result.gravityGradient_Eotvos);
fprintf('Runtime: %.2f s\n',result.runtimeSeconds);

end


function kernel = angular_kernel(grid,nmax)
lat = linspace(max(grid.latitude),min(grid.latitude),grid.nlat).';
p = zeros(nmax+1,nmax+1,grid.nlat);
for i = 1:grid.nlat
    p(:,:,i) = legendre(90-lat(i),nmax);
end
w = sind(90-lat).'*grid.dlat*pi/180/(4*pi);
kernel = cell(1,nmax+1);
for m = 0:nmax
    kernel{m+1} = reshape(p(m+1:end,m+1,:),nmax-m+1,grid.nlat).*w;
end
end


function [C,S] = analyze_shell(rho,grid,nmax,kernel)
half = grid.nlon/2;
values = reshape(rho,grid.nlon,grid.nlat).';
values = fliplr(values(:,[half+1:grid.nlon,1:half]));
F = fft(values*grid.dlon*pi/180,grid.nlon,2);
C = zeros(nmax+1);
S = C;
for m = 0:nmax
    c = kernel{m+1}*real(F(:,m+1));
    s = kernel{m+1}*imag(F(:,m+1));
    C(m+1:end,m+1) = c;
    S(m+1:end,m+1) = s;
end
end


function print_field(name,field)
v = field(:);
fprintf('%s: min %.6f, max %.6f, mean %.6f, STD %.6f, RMS %.6f\n', name,min(v),max(v),mean(v),std(v),sqrt(mean(v.^2)));   
end
