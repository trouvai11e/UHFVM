function [FKQ, Jxieta, Jxy] = generateBilinearMapping(Mesh, xi, eta)
%% generate unique bilinear mapping from reference element onto quadrilateral element

node = Mesh.node;
elem = Mesh.elem;

x1 = node(elem(:, 1), 1); y1 = node(elem(:, 1), 2);
x2 = node(elem(:, 2), 1); y2 = node(elem(:, 2), 2);
x3 = node(elem(:, 3), 1); y3 = node(elem(:, 3), 2);
x4 = node(elem(:, 4), 1); y4 = node(elem(:, 4), 2);

a1 = x2 - x1; b1 = y2 - y1;
a2 = x3 - x1; b2 = y3 - y1;
a3 = x4 - x3 - x2 + x1;
b3 = y4 - y3 - y2 + y1;

% compute unique invertible bilinear mapping
x = x1 + a1 .* xi + a2 .* eta + a3 .* xi .* eta;
y = y1 + b1 .* xi + b2 .* eta + b3 .* xi .* eta;
FKQ = [x, y];

% compute determinant of the above transformation's Jacobi
Jxieta.J11 = a1 + a3 .* eta;
Jxieta.J12 = a2 + a3 .* xi;
Jxieta.J21 = b1 + b3 .* eta;
Jxieta.J22 = b2 + b3 .* xi;
Jxieta.det = Jxieta.J11 .* Jxieta.J22 - Jxieta.J12 .* Jxieta.J21;
% and its invertible transformation Jxy
Jxy.J11 = Jxieta.J22 ./ Jxieta.det;
Jxy.J12 = -Jxieta.J12 ./ Jxieta.det;
Jxy.J21 = -Jxieta.J21 ./ Jxieta.det;
Jxy.J22 = Jxieta.J11 ./ Jxieta.det;
Jxy.det = Jxy.J11 .* Jxy.J22 - Jxy.J12 .* Jxy.J21;

end