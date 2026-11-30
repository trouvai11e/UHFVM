function F = fvemAssembleRHS(Mesh, PDE, Option)
%% assemble right hand vector for Qk element
%
% If k = 3, the schematic diagram of the assemble matrix is as follows
%
% P3  --- P10 --- P9  --- P4
% |       |       |       |
% P11 --- P15 --- P16 --- P8
% |       |       |       |
% P12 --- P13 --- P14 --- P7
% |       |       |       |
% P1  --- P5  --- P6  --- P2
%

% input arguments
node = Mesh.node;
elem = Mesh.elem;
k = Option.nQk;
% important constants
Ndof = size(node, 1);
F = zeros(Ndof, 1);

if isfield(PDE, 'f')
    ek = Mesh.ek;
    quadOrder = Option.quadOrder;
    
    % firstly, for 4 vertices
    FP1 = areaquadf(PDE.f, Mesh, 0, ek(1), 0, ek(1), quadOrder);
    FP2 = areaquadf(PDE.f, Mesh, ek(k), 1, 0, ek(1), quadOrder);
    FP3 = areaquadf(PDE.f, Mesh, 0, ek(1), ek(k), 1, quadOrder);
    FP4 = areaquadf(PDE.f, Mesh, ek(k), 1, ek(k), 1, quadOrder);
    iiPk = elem(:, 1:4);
    F = F + accumarray(iiPk(:), [FP1; FP2; FP3; FP4], [Ndof, 1]);

    % secondly, for 4 sides
    % bottom edge
    for i = 1 : k-1
        iiPk = elem(:, 4+i);
        FPk = areaquadf(PDE.f, Mesh, ek(i), ek(i+1), 0, ek(1), quadOrder);
        F = F + accumarray(iiPk(:), FPk, [Ndof, 1]);
    end
    % right edge
    for i = 1 : k-1
        iiPk = elem(:, 4+k-1+i);
        FPk = areaquadf(PDE.f, Mesh, ek(k), 1, ek(i), ek(i+1), quadOrder);
        F = F + accumarray(iiPk(:), FPk, [Ndof, 1]);
    end
    % top edge
    for i = 1 : k-1
        iiPk = elem(:, 4+(k-1)*2+i);
        FPk = areaquadf(PDE.f, Mesh, ek(k-i), ek(k-i+1), ek(k), 1, quadOrder);
        F = F + accumarray(iiPk(:), FPk, [Ndof, 1]);
    end
    % left edge
    for i = 1 : k-1
        iiPk = elem(:, 4+(k-1)*3+i);
        FPk = areaquadf(PDE.f, Mesh, 0, ek(1), ek(k-i), ek(k-i+1), quadOrder);
        F = F + accumarray(iiPk(:), FPk, [Ndof, 1]);
    end

    % finally, for interior nodes
    for i = 1 : k-1
        for j = 1 : k-1
            ind = (i - 1) * (k - 1) + j;
            iiPk = elem(:, end - ((k-1)^2 - ind));
            FPk = areaquadf(PDE.f, Mesh, ek(j), ek(j+1), ek(i), ek(i+1), quadOrder);
            F = F + accumarray(iiPk(:), FPk, [Ndof, 1]);
        end
    end
    % end if
else
    error("The setting of PDE data is wrong!!!");
end

end

function result = areaquadf(f, Mesh, a, b, c, d, quadOrder)

FKQ1 = generateBilinearMapping(Mesh, a, c);
FKQ4 = generateBilinearMapping(Mesh, b, d);
xmin = FKQ1(:, 1); xmax = FKQ4(:, 1);
ymin = FKQ1(:, 2); ymax = FKQ4(:, 2);

Jx = (xmax - xmin) / 2; bx = (xmax + xmin) / 2;
Jy = (ymax - ymin) / 2; by = (ymax + ymin) / 2;
[Gpts, Gwts] = JacobiGQ(0, 0, quadOrder);
lenGQ = length(Gwts);
result = 0;

for i = 1 : lenGQ
    for j = 1 : lenGQ
        x = Jx * Gpts(i) + bx;
        y = Jy * Gpts(j) + by;
        fv = f([x, y]);
        result = result + Gwts(i) * Gwts(j) * fv .* Jx .* Jy;
    end
end

end