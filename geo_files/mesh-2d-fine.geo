size = 0.05;

Point(1) = {0, 0, 0, size};
Point(2) = {0, 1, 0, size};
Point(3) = {1, 1, 0, size};
Point(4) = {0.5, 0, 0, size};

//+
Line(1) = {1, 2};
//+
Line(2) = {2, 3};
//+
Line(3) = {3, 4};
//+
Line(4) = {4, 1};
//+
Curve Loop(1) = {1, 2, 3, 4};
//+
Plane Surface(1) = {1};
//+
Physical Curve("Dirichlet", 5) = {4, 3, 2};
//+
Physical Curve("Neumann", 6) = {1};
//+
Physical Surface("Area", 7) = {1};
