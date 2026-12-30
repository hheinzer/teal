SetFactory("OpenCASCADE");
n = 8;

Rectangle(1) = {0, 0, 0, 1, 1, 0};
Rectangle(2) = {0, 1, 0, 1, 1, 0};
Rectangle(3) = {1, 1, 0, 1, 1, 0};
Coherence;
Extrude {0, 0, 1} { Surface{1}; Surface{2}; Surface{3}; Layers {n}; Recombine; }

Transfinite Curve {:} = (n + 1) Using Progression 1;
Transfinite Surface {1, 2, 3};
Recombine Surface {1, 2, 3};

Physical Surface("wall") = {1, 2, 3, 4, 5, 7, 8, 10, 11, 12, 13, 14, 15, 16};
Physical Volume("domain") = {1, 2, 3};
