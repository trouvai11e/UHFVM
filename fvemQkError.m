function Errs = fvemQkError(Mesh, PDE, Option)
%% compute error estimate and convergence

maxIt = Option.maxIt;
L2error = zeros(maxIt, 1);
H1error = zeros(maxIt, 1);
H1SCerror = zeros(maxIt, 1);
Maxerror = zeros(maxIt, 1);
Dofs = zeros(maxIt, 1);
H = zeros(maxIt, 1);
% l = 1;
for k = 1 : maxIt
    fprintf("N = %4d working ", 1/Mesh.h);
    tic
    uh = fvemQkSolver(Mesh, PDE, Option);
    toc
    fprintf("\n")
    H(k, 1) = Mesh.h;
    Dofs(k, 1) = size(Mesh.node, 1);
    L2error(k, 1) = getQkL2error(Mesh, PDE, Option, uh);
    H1error(k, 1) = getQkH1error(Mesh, PDE, Option, uh);
    H1SCerror(k, 1) = getQkH1SCerror(Mesh, PDE, Option, uh);
    Maxerror(k, 1) = getQkMaxerror(Mesh, PDE, Option, uh);
    % update
    % l = l + 1;
    % Mesh = generateRectangleMesh(Option, 1/2^(l+1));
    Mesh = generateRectangleMesh(Option, Mesh.h/2);
end
% L2order = log2(L2error(1:end-1) ./ L2error(2:end));
% H1order = log2(H1error(1:end-1) ./ H1error(2:end));
% H1SCorder = log2(H1SCerror(1:end-1) ./ H1SCerror(2:end));
L2order = log(L2error(1:end-1) ./ L2error(2:end)) ./ log(H(1:end-1) ./ H(2:end));
H1order = log(H1error(1:end-1) ./ H1error(2:end)) ./ log(H(1:end-1) ./ H(2:end));
H1SCorder = log(H1SCerror(1:end-1) ./ H1SCerror(2:end)) ./ log(H(1:end-1) ./ H(2:end));
Maxorder = log(Maxerror(1:end-1) ./ Maxerror(2:end)) ./ log(H(1:end-1) ./ H(2:end));

%% output
Errs.H = H;
Errs.Dofs = Dofs;
Errs.L2 = L2error;
Errs.H1 = H1error;
Errs.H1sc = H1SCerror;
Errs.Max = Maxerror;
Errs.L2order = L2order;
Errs.H1order = H1order;
Errs.H1SCorder = H1SCorder;
Errs.Maxorder = Maxorder;

end