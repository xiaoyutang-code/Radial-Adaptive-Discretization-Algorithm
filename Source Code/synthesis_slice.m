function [gravityPotential,gravityDisturbance,gravityGradient] = synthesis_slice(Cnm,Snm,grid,settings)
%spherical synthesis
R = settings.referenceRadiusM;
rp = R+settings.observationHeightKm*1000;
GM = settings.GM;
nmax = settings.nmax;
lat = linspace(max(grid.latitude),min(grid.latitude),grid.nlat);
gravityPotential = zeros(grid.nlat,grid.nlon);
gravityDisturbance = gravityPotential;
gravityGradient = gravityPotential;
for i = 1:grid.nlat
    pnm = legendre(90-lat(i),nmax);
    CS_p = zeros(nmax+1,1);
    CS_a = CS_p;
    CS_g = CS_p;
    for m = 0:nmax
        ap = 0; bp = 0;
        aa = 0; ba = 0;
        ag = 0; bg = 0;
        for n = m:nmax
            p = (R/rp)^(n+1);
            a = (n+1)*p/rp;
            g = (n+1)*(n+2)*p/(rp*rp);
            ap = ap+Cnm(n+1,m+1)*pnm(n+1,m+1)*p;
            bp = bp+Snm(n+1,m+1)*pnm(n+1,m+1)*p;
            aa = aa+Cnm(n+1,m+1)*pnm(n+1,m+1)*a;
            ba = ba+Snm(n+1,m+1)*pnm(n+1,m+1)*a;
            ag = ag+Cnm(n+1,m+1)*pnm(n+1,m+1)*g;
            bg = bg+Snm(n+1,m+1)*pnm(n+1,m+1)*g;
        end
        CS_p(m+1) = complex(ap/2,-bp/2);
        CS_a(m+1) = complex(aa/2,-ba/2);
        CS_g(m+1) = complex(ag/2,-bg/2);
    end
    gravityPotential(i,:) = 2*real(fft(CS_p,grid.nlon));
    gravityDisturbance(i,:) = 2*real(fft(CS_a,grid.nlon));
    gravityGradient(i,:) = 2*real(fft(CS_g,grid.nlon));
end
half = grid.nlon/2;
permutation = [half+1:grid.nlon,1:half];
gravityPotential = fliplr(gravityPotential(:,permutation)* (GM/R));
gravityDisturbance = fliplr(gravityDisturbance(:,permutation)* (GM/R));
gravityGradient = fliplr(gravityGradient(:,permutation)* (GM/R));
end
