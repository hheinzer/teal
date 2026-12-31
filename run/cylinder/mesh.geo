SetFactory("OpenCASCADE");
inner = 1;
outer = 40;
length = 1;
n = 100;

Rectangle(1) = {0, -outer / 2, 0, length * outer, outer, 0};
Disk(2) = {0, 0, 0, inner / 2, inner / 2};
Disk(3) = {0, 0, 0, outer / 2, outer / 2};
BooleanUnion{ Surface{1}; Delete; }{ Surface{3}; Delete; }
BooleanDifference{ Surface{1}; Delete; }{ Surface{2}; Delete; }
Extrude {0, 0, 1} { Surface{1}; Layers {1}; Recombine; }

Transfinite Curve {5} = 2 * (n + 1) Using Progression 1;

Field[1] = Distance;
Field[1].CurvesList = {5};

Field[2] = Threshold;
Field[2].InField = 1;
Field[2].SizeMin = Pi * inner / (2 * n);
Field[2].SizeMax = 2;
Field[2].DistMin = 0;
Field[2].DistMax = outer;

Field[3] = Box;
Field[3].VIn = 0.2;
Field[3].VOut = 2;
Field[3].XMin = 0;
Field[3].XMax = 20;
Field[3].YMin = -3;
Field[3].YMax = 3;
Field[3].Thickness = outer / 2;

Field[4] = Min;
Field[4].FieldsList = {2, 3};
Background Field = 4;
Mesh.MeshSizeExtendFromBoundary = 0;

Physical Surface("wall", 20) = {6};
Physical Surface("farfield", 21) = {4, 2, 3, 5};
Physical Volume("domain", 22) = {1};
