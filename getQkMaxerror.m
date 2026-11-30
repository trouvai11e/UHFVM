function result = getQkMaxerror(Mesh, PDE, Option, uh)
%% compute Max error estimate

U = PDE.exactu(Mesh.node);
result = max(abs(U-uh));

end