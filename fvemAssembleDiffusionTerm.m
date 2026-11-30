function L = fvemAssembleDiffusionTerm(Mesh, PDE, Option)

% input arguments
node = Mesh.node;
elem = Mesh.elem;
k = Option.nQk;

% important constants
Ndof = size(node, 1);
nv = size(elem, 2);
L = sparse(Ndof, Ndof);

if isfield(PDE, 'epsilon')
    ek = Mesh.ek;
    
    jj = elem(:);
    % firstly, for 4 vertices
    sptsdy = [ek(1), 0; ek(k), ek(1); ek(1), ek(k); ek(k), 1];
    eptsdy = [ek(1), ek(1); ek(k), 0; ek(1), 1; ek(k), ek(k)];
    sptsdx = [ek(1), ek(1); 1, ek(1); 0, ek(k); ek(k), ek(k)];
    eptsdx = [0, ek(1); ek(k), ek(1); ek(1), ek(k); 1, ek(k)];
    for i = 1 : 4
        iiPk = repmat(elem(:, i), nv, 1);
        LPkdy = linequadDphi(Mesh, PDE, Option, sptsdy(i, :), eptsdy(i, :));
        LPkdx = linequadDphi(Mesh, PDE, Option, sptsdx(i, :), eptsdx(i, :));
        L = L - sparse(iiPk, jj, LPkdy(:), Ndof, Ndof) + sparse(iiPk, jj, LPkdx(:), Ndof, Ndof);
    end

    % secondly, for 4 sides
    % bottom edge
    for i = 1 : k-1
        iiPk = repmat(elem(:, 4+i), nv, 1);
        LPkdy = linequadDphi(Mesh, PDE, Option, [ek(i+1), 0], [ek(i+1), ek(1)])...
              + linequadDphi(Mesh, PDE, Option, [ek(i), ek(1)], [ek(i), 0]);
        LPkdx = linequadDphi(Mesh, PDE, Option, [ek(i+1), ek(1)], [ek(i), ek(1)]);
        L = L - sparse(iiPk, jj, LPkdy(:), Ndof, Ndof) + sparse(iiPk, jj, LPkdx(:), Ndof, Ndof);
    end
    % right edge
    for i = 1 : k-1
        iiPk = repmat(elem(:, 4+k-1+i), nv, 1);
        LPkdy = linequadDphi(Mesh, PDE, Option, [ek(k), ek(i+1)], [ek(k), ek(i)]);
        LPkdx = linequadDphi(Mesh, PDE, Option, [1, ek(i+1)], [ek(k), ek(i+1)])...
              + linequadDphi(Mesh, PDE, Option, [ek(k), ek(i)], [1, ek(i)]);
        L = L - sparse(iiPk, jj, LPkdy(:), Ndof, Ndof) + sparse(iiPk, jj, LPkdx(:), Ndof, Ndof);
    end
    % top edge
    for i = 1 : k-1
        iiPk = repmat(elem(:, 4+(k-1)*2+i), nv, 1);
        LPkdy = linequadDphi(Mesh, PDE, Option, [ek(k-i), 1], [ek(k-i), ek(k)])...
              + linequadDphi(Mesh, PDE, Option, [ek(k-i+1), ek(k)], [ek(k-i+1), 1]);
        LPkdx = linequadDphi(Mesh, PDE, Option, [ek(k-i), ek(k)], [ek(k-i+1), ek(k)]);
        L = L - sparse(iiPk, jj, LPkdy(:), Ndof, Ndof) + sparse(iiPk, jj, LPkdx(:), Ndof, Ndof);
    end
    % left edge
    for i = 1 : k-1
        iiPk = repmat(elem(:, 4+(k-1)*3+i), nv, 1);
        LPkdy = linequadDphi(Mesh, PDE, Option, [ek(1), ek(k-i)], [ek(1), ek(k-i+1)]);
        LPkdx = linequadDphi(Mesh, PDE, Option, [0, ek(k-i)], [ek(1), ek(k-i)])...
              + linequadDphi(Mesh, PDE, Option, [ek(1), ek(k-i+1)], [0, ek(k-i+1)]);
        L = L - sparse(iiPk, jj, LPkdy(:), Ndof, Ndof) + sparse(iiPk, jj, LPkdx(:), Ndof, Ndof);
    end

    % finally, for interior nodes
    for i = 1 : k-1
        for j = 1 : k-1
            ind = (i - 1) * (k - 1) + j;
            iiPk = repmat(elem(:, end - ((k-1)^2 - ind)), nv, 1);
            LPkdy = linequadDphi(Mesh, PDE, Option, [ek(j+1), ek(i)], [ek(j+1), ek(i+1)])...
                  + linequadDphi(Mesh, PDE, Option, [ek(j), ek(i+1)], [ek(j), ek(i)]);
            LPkdx = linequadDphi(Mesh, PDE, Option, [ek(j), ek(i)], [ek(j+1), ek(i)])...
                  + linequadDphi(Mesh, PDE, Option, [ek(j+1), ek(i+1)], [ek(j), ek(i+1)]);
            L = L - sparse(iiPk, jj, LPkdy(:), Ndof, Ndof) + sparse(iiPk, jj, LPkdx(:), Ndof, Ndof);
        end
    end
else
    return;
end

end

function result = linequadDphi(Mesh, PDE, Option, spts, epts)

x1 = spts(1); y1 = spts(2);
x2 = epts(1); y2 = epts(2);
[Gpts, Gwts] = JacobiGQ(0, 0, Option.quadOrder);
lenGQ = length(Gwts);
result = 0;

if x1 == x2
    xi = x1;
    etamax = max([y1, y2]);
    etamin = min([y1, y2]);
    Jeta = (etamax - etamin) / 2; beta = (etamax + etamin) / 2;
    for i = 1 : lenGQ
        eta = Jeta * Gpts(i) + beta;
        [~, Dphi] = generateReferenceBasis([xi, eta], Option.nQk, Mesh.meshType);
        [FKQ, Jxieta, Jxy] = generateBilinearMapping(Mesh, xi, eta);
        diffusionTensor = PDE.alpha(FKQ);
        diffusionCoeifficents = diffusionTensor(:, 1) .* Dphi(:, 1, :) .* Jxy.J11...
            + diffusionTensor(:, 2) .* Dphi(:, 2, :) .* Jxy.J22;    
        result = result + Gwts(i) * diffusionCoeifficents .* Jxieta.J22 * Jeta;
    end
    if y1 > y2
        result = -result;
    end
elseif y1 == y2
    eta = y1;
    ximax = max([x1, x2]);
    ximin = min([x1, x2]);
    Jxi = (ximax - ximin) / 2; bxi = (ximax + ximin) / 2;
    for i = 1 : lenGQ
        xi = Jxi * Gpts(i) + bxi;
        [~, Dphi] = generateReferenceBasis([xi, eta], Option.nQk, Mesh.meshType);
        [FKQ, Jxieta, Jxy] = generateBilinearMapping(Mesh, xi, eta);
        diffusionTensor = PDE.alpha(FKQ);
        diffusionCoeifficents = diffusionTensor(:, 3) .* Dphi(:, 1, :) .* Jxy.J11...
            + diffusionTensor(:, 4) .* Dphi(:, 2, :) .* Jxy.J22;
        result = result + Gwts(i) * diffusionCoeifficents .* Jxieta.J11 * Jxi;
    end
    if x1 > x2
        result = -result;
    end
end

end
