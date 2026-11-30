function result = getQkL2error(Mesh, PDE, Option, uh)
%% compute L2 error estimate

% node = Mesh.node;
elem = Mesh.elem;
nv = size(elem, 2);
[Gpts, Gwts] = JacobiGQ(0, 0, Option.quadOrder);
lenGQ = length(Gwts);
result = 0;

for i = 1 : lenGQ
    for j = 1 : lenGQ
        xi = 0.5 * Gpts(i) + 0.5;
        eta = 0.5 * Gpts(j) + 0.5;
        [FKQ, Jxieta, ~] = generateBilinearMapping(Mesh, xi, eta);
        phi = generateReferenceBasis([xi, eta], Option.nQk, Mesh.meshType);
        uv = PDE.exactu(FKQ);
        uhv = 0;
        for k = 1 : nv
            uhv = uhv + uh(elem(:, k)) * phi(k);
        end
        result = result + Gwts(i) * Gwts(j) * (uv - uhv).^2 .* Jxieta.det * 0.25;
    end
end

result = sqrt(sum(result));

end