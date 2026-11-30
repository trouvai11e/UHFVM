function M = fvemAssembleReactionTerm(Mesh, PDE, Option)
% input arguments
node = Mesh.node;
elem = Mesh.elem;
k = Option.nQk;

% important constants
Ndof = size(node, 1);
nv = size(elem, 2);
M = sparse(Ndof, Ndof);

if isfield(PDE, 'gamma')
    ek = Mesh.ek;

    % firstly, for 4 vertices
    MP1 = areaquadgamma(Mesh, PDE, Option, 0, ek(1), 0, ek(1));
    MP2 = areaquadgamma(Mesh, PDE, Option, ek(k), 1, 0, ek(1));
    MP3 = areaquadgamma(Mesh, PDE, Option, 0, ek(1), ek(k), 1);
    MP4 = areaquadgamma(Mesh, PDE, Option, ek(k), 1, ek(k), 1);
    M = M + sparse(repmat(elem(:, 1), nv, 1), elem(:), MP1(:), Ndof, Ndof)...
        + sparse(repmat(elem(:, 2), nv, 1), elem(:), MP2(:), Ndof, Ndof)...
        + sparse(repmat(elem(:, 3), nv, 1), elem(:), MP3(:), Ndof, Ndof)...
        + sparse(repmat(elem(:, 4), nv, 1), elem(:), MP4(:), Ndof, Ndof);

    % secondly, for 4 sides
    % bottom edge
    for i = 1 : k-1
        iiPk = repmat(elem(:, 4+i), nv, 1);
        MPk = areaquadgamma(Mesh, PDE, Option, ek(i), ek(i+1), 0, ek(1));
        M = M + sparse(iiPk, elem(:), MPk(:), Ndof, Ndof);
    end
    % right edge
    for i = 1 : k-1
        iiPk = repmat(elem(:, 4+k-1+i), nv, 1);
        MPk = areaquadgamma(Mesh, PDE, Option, ek(k), 1, ek(i), ek(i+1));
        M = M + sparse(iiPk, elem(:), MPk(:), Ndof, Ndof);
    end
    % top edge
    for i = 1 : k-1
        iiPk = repmat(elem(:, 4+(k-1)*2+i), nv, 1);
        MPk = areaquadgamma(Mesh, PDE, Option, ek(k-i), ek(k-i+1), ek(k), 1);
        M = M + sparse(iiPk, elem(:), MPk(:), Ndof, Ndof);
    end
    % left edge
    for i = 1 : k-1
        iiPk = repmat(elem(:, 4+(k-1)*3+i), nv, 1);
        MPk = areaquadgamma(Mesh, PDE, Option, 0, ek(1), ek(k-i), ek(k-i+1));
        M = M + sparse(iiPk, elem(:), MPk(:), Ndof, Ndof);
    end

    % finally, for interior nodes
    for i = 1 : k-1
        for j = 1 : k-1
            ind = (i - 1) * (k - 1) + j;
            iiPk = repmat(elem(:, end - ((k-1)^2 - ind)), nv, 1);
            MPk = areaquadgamma(Mesh, PDE, Option, ek(j), ek(j+1), ek(i), ek(i+1));
            M = M + sparse(iiPk, elem(:), MPk(:), Ndof, Ndof);
        end
    end

    % M = sum(M, 2);
    % M = diag(M);
else
    return;
end

end

function result = areaquadgamma(Mesh, PDE, Option, a, b, c, d)
Jxi = (b - a) / 2; bxi = (b + a) / 2;
Jeta = (d - c) / 2; beta = (d + c) / 2;
[Gpts, Gwts] = JacobiGQ(0, 0, Option.quadOrder);
lenGQ = length(Gwts);
result = 0;

for i = 1 : lenGQ
    for j = 1 : lenGQ
        xi = Jxi * Gpts(i) + bxi;
        eta = Jeta * Gpts(j) + beta;
        phi = generateReferenceBasis([xi, eta], Option.nQk, Mesh.meshType);
        [FKQ, Jxieta, ~] = generateBilinearMapping(Mesh, xi, eta);
        gammav = PDE.gamma(FKQ);
        result = result + Gwts(i) * Gwts(j) * gammav .* phi .* Jxieta.det .* Jxi .* Jeta;
    end
end

end