n = 4;

Point(1) = {0, 0, 0, 1 / n};
Point(2) = {1, 0, 0, 1 / n};
Point(3) = {1, 1, 0, 1 / n};
Point(4) = {0, 1, 0, 1 / n};
Line(1) = {1, 2};
Line(2) = {2, 3};
Line(3) = {3, 4};
Line(4) = {4, 1};
Curve Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};

Field[1] = BoundaryLayer;
Field[1].CurvesList = {1};
Field[1].PointsList = {1, 2};
Field[1].Size = 0.05;
Field[1].Ratio = 1.3;
Field[1].Thickness = 0.25;
Field[1].Quads = 1;
BoundaryLayer Field = 1;

out[] = Extrude {0, 0, 1} { Surface{1}; Layers{n}; Recombine; };
Periodic Surface {out[0]} = {1} Translate {0, 0, 1};

Physical Surface("back") = {1};
Physical Surface("front") = {out[0]};
Physical Surface("wall") = {out[2], out[3], out[4], out[5]};
Physical Volume("domain") = {out[1]};
