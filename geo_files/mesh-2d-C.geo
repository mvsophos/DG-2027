size = 0.2;

Point(1) = {0, 0, 0, size};
Point(2) = {0, 3, 0, size};
Point(3) = {4, 3, 0, size};
Point(4) = {4, 2, 0, size};
Point(5) = {1, 2, 0, size};
Point(6) = {1, 1, 0, size};
Point(7) = {4, 1, 0, size};
Point(8) = {4, 0, 0, size};

//+
Line(1) = {1, 2};
//+
Line(2) = {2, 3};
//+
Line(3) = {3, 4};
//+
Line(4) = {4, 5};
//+
Line(5) = {5, 6};
//+
Line(6) = {6, 7};
//+
Line(7) = {7, 8};
//+
Line(8) = {8, 1};
//+
Curve Loop(1) = {1, 2, 3, 4, 5, 6, 7, 8};
//+
Plane Surface(1) = {1};
//+
Physical Curve("Dirichlet", 11) = {7, 3};
//+
Physical Curve("Neumann", 12) = {1, 2, 4, 5, 6, 8};
//+
Physical Surface("Area", 13) = {1};
