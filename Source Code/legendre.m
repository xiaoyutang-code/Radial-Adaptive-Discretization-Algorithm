function pnm = legendre(rlat,nmax)
% Fully normalized associated Legendre functions (colatitude in degrees).

pnm = zeros(nmax+1,nmax+1);
z = cosd(rlat);
p = plmbar(nmax,z);

for n = 0:nmax
    for m = 0:n
        k = n*(n+1)/2+m+1;
        pnm(n+1,m+1) = p(k);
    end
end
end
