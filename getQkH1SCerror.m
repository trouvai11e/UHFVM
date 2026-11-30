function result = getQkH1SCerror(Mesh, PDE, Option, uh)
%% compute H1 superclossness error estimate

node = Mesh.node;
elem = Mesh.elem;
nv = size(elem, 2);
[Gpts, Gwts] = JacobiGQ(0, 0, Option.quadOrder);
lenGQ = length(Gwts);
result = 0;

for i = 1 : lenGQ
    for j = 1 : lenGQ
        xi = 0.5 * Gpts(i) + 0.5;
        eta = 0.5 * Gpts(j) + 0.5;
        [~, Jxieta, Jxy] = generateBilinearMapping(Mesh, xi, eta);
        [~, Dphi] = generateReferenceBasis([xi, eta], Option.nQk, Mesh.meshType);
        Duhx = 0;
        Duhy = 0;
        for k = 1 : nv
            Duhx = Duhx + (PDE.exactu(node(elem(:, k), :)) - uh(elem(:, k))) * Dphi(:, 1, k) .* Jxy.J11;
            Duhy = Duhy + (PDE.exactu(node(elem(:, k), :)) - uh(elem(:, k))) * Dphi(:, 2, k) .* Jxy.J22;
        end
        result = result + Gwts(i) * Gwts(j) * ((Duhx).^2 + (Duhy).^2) .* Jxieta.det * 0.25;
    end
end

result = sqrt(sum(result));
end