% make_exact_gyroid_slice.m
% HX-v2 exact (asymmetric) gyroid slice for printing.
%   Metal = cB < F < cA   ->  wastewater channels 40 %, clean-water channels 25 %, metal 35 %
%   F = sin(kx)cos(ky) + sin(ky)cos(kz) + sin(kz)cos(kx),  k = 2*pi/5.5 mm
% Output: a closed STL in mm, sitting on z = 0.

clear; clc;

%% ---- settings -------------------------------------------------------
a      = 5.5;        % cell size (mm)
cA     = 0.3094;     % wall face on the wastewater side
cB     = -0.7662;    % wall face on the clean-water side
R      = 37.3;       % slice radius (75 mm bore / 2 minus 0.2 mm clearance)
HEADER = false;      % false = core slice, true = header slice (with sealing skins)
HALF   = true;       % true = half disc (x >= 0) for the half-section housing
h      = 0.2;        % grid step (mm). 0.2 is good; 0.15 is smoother but ~2x RAM
fname  = 'HXv2_exact_slice.stl';

if HEADER
    H = 18.75;       % header zone length
    zphase = 0;      % lattice starts here
else
    H = 22;          % 4 cells, so every core slice is identical and they stack seamlessly
    zphase = 18.75;  % continues the pattern from the header slice
end
Rdes  = 37.5;        % design bore radius (skins are defined from it)
tskin = 1.0;         % skin thickness (mm)
trim  = 0.6;         % outer rim ring on core slices (holds loose lattice ends; the shell does this in the real part)

%% ---- field -----------------------------------------------------------
if HALF, xv = -1:h:R+1; else, xv = -R-1:h:R+1; end
[X, Y, Z] = meshgrid(xv, -R-1:h:R+1, -1:h:H+1);
X = single(X); Y = single(Y); Z = single(Z);
k  = 2*pi/a;
Zp = Z + zphase;
F  = sin(k*X).*cos(k*Y) + sin(k*Y).*cos(k*Zp) + sin(k*Zp).*cos(k*X);
r  = sqrt(X.^2 + Y.^2);
clear Zp

f = max(F - cA, cB - F);                          % < 0 inside the wall
if HEADER
    endSkin  = Z <= tskin;                        % end facing the cone: closes the clean side, wastewater stays open
    sideSkin = (r >= Rdes - tskin) & ~endSkin;    % outer band: closes the wastewater side, clean water enters sideways
    f(endSkin)  = F(endSkin) - cA;
    f(sideSkin) = cB - F(sideSkin);
else
    f = min(f, (R - trim) - r);                   % rim ring
end
clear F

f = max(f, r - R);                                % clip to the disc
f = max(f, max(-Z, Z - H));                       % clip to the height
if HALF, f = max(f, -X); end                      % half disc
f(abs(f) < 1e-6) = 1e-6;                          % keep grid points off the isovalue (gives a closed mesh)
clear r

%% ---- surface and STL -------------------------------------------------
fv = isosurface(X, Y, Z, f, 0);
clear X Y Z f
V = double(fv.vertices); T = fv.faces;

% outward normals: flip if the signed volume comes out negative
v1 = V(T(:,1),:); v2 = V(T(:,2),:); v3 = V(T(:,3),:);
vol = sum(dot(v1, cross(v2, v3, 2), 2)) / 6;
if vol < 0, T = T(:, [1 3 2]); vol = -vol; end

stlwrite(triangulation(T, V), fname);
if HALF, Vdisc = 0.5*pi*R^2*H; else, Vdisc = pi*R^2*H; end
fprintf('%s: %d triangles, metal fraction %.3f (design 0.35 core)\n', fname, size(T,1), vol / Vdisc);
