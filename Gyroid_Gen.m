% HX-v2 exact gyroid slice: wall between cB and cA, cell 5.5 mm
a  = 5.5;  cA = 0.3094;  cB = -0.7662;
R  = 37.3;          % 37.5 bore minus 0.2 clearance
H  = 22;            % slice height = 4 cells
h  = 0.15;          % grid step (mm): smaller = smoother, more RAM
[X,Y,Z] = meshgrid(-R-1:h:R+1, -R-1:h:R+1, -1:h:H+1);
k  = 2*pi/a;
F  = sin(k*X).*cos(k*Y) + sin(k*Y).*cos(k*Z) + sin(k*Z).*cos(k*X);
f  = max(F - cA, cB - F);                 % < 0 inside the wall
f  = max(f, sqrt(X.^2+Y.^2) - R);         % clip to the disc
f  = max(f, max(-Z, Z - H));              % clip to the height
% half disc for the half-section housing: uncomment the next line
% f = max(f, -X);
fv = isosurface(X, Y, Z, f, 0);
stlwrite(triangulation(fv.faces, fv.vertices), 'HXv2_exact_slice.stl');