function rhoShell = radial_volume_density(shellBottom,shellTop,boundaries,densityContrast,R)
%RADIAL_VOLUME_DENSITY Spherical volume-weighted density contrast in the shell.
denominator = radial_power_difference(shellBottom,shellTop,R,3);
moment = zeros(size(boundaries{1}));

for j = 1:numel(densityContrast)

    lower = max(shellBottom,boundaries{j+1});
    upper = min(shellTop,boundaries{j});
    mask = upper>lower;

    segment = radial_power_difference(lower(mask),upper(mask),R,3);
    rho = densityContrast{j};
    moment(mask) = moment(mask)+rho(mask).*segment;

end

rhoShell = moment./denominator;

end
