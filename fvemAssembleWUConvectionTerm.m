function C = fvemAssembleWUConvectionTerm(Mesh, PDE, Option, omega)

% input arguments
node = Mesh.node;
elem = Mesh.elem;
k = Option.nQk;

% important constants
Ndof = size(node, 1);
nv = size(elem, 2);
C = sparse(Ndof, Ndof);

if isfield(PDE, 'beta')
    ek = Mesh.ek;

    [iKupdy, iKupdx, upFlagdy, upFlagdx] = getUpwindInfo(Mesh, PDE, Option);
    % [iKupdy, iKupdx, upFlagdy, upFlagdx] = getAllUpInfo(Mesh, PDE, Option);
    % weighted upwind in all dual boundary
    % iKupdy = repmat(iKupdy(:, 1), 1, size(iKupdy, 2));
    % iKupdx = repmat(iKupdx(:, 1), 1, size(iKupdx, 2));
    % upFlagdy = repmat(upFlagdy(:, 1), 1, size(upFlagdy, 2));
    % upFlagdx = repmat(upFlagdx(:, 1), 1, size(upFlagdx, 2));

    % first, for 4 vertices
    sptsdy = [ek(1), 0; ek(k), ek(1); ek(1), ek(k); ek(k), 1];
    eptsdy = [ek(1), ek(1); ek(k), 0; ek(1), 1; ek(k), ek(k)];
    sptsdx = [ek(1), ek(1); 1, ek(1); 0, ek(k); ek(k), ek(k)];
    eptsdx = [0, ek(1); ek(k), ek(1); ek(1), ek(k); 1, ek(k)];
    indKdy = [1, k^2, k+1, k*(k+1)];
    indKdx = [1, k+1, k^2, k*(k+1)];
    for i = 1 : 4
        % calc all quadratures
        dataKdy = linequadPhi(Mesh, PDE, Option, sptsdy(i, :), eptsdy(i, :));
        dataKupdypos = linequadPhi(Mesh, PDE, Option, [sptsdy(i, 1)+1, sptsdy(i, 2)], [eptsdy(i, 1)+1, eptsdy(i, 2)]);
        dataKupdyneg = linequadPhi(Mesh, PDE, Option, [sptsdy(i, 1)-1, sptsdy(i, 2)], [eptsdy(i, 1)-1, eptsdy(i, 2)]);
        C = assembleMatC(C, elem, i, indKdy(i), iKupdy, upFlagdy, dataKdy, dataKupdypos, dataKupdyneg, omega, 'dy');

        % for dx
        dataKdx = linequadPhi(Mesh, PDE, Option, sptsdx(i, :), eptsdx(i, :));
        dataKupdxpos = linequadPhi(Mesh, PDE, Option, [sptsdx(i, 1), sptsdx(i, 2)-1], [eptsdx(i, 1), eptsdx(i, 2)-1]);
        dataKupdxneg = linequadPhi(Mesh, PDE, Option, [sptsdx(i, 1), sptsdx(i, 2)+1], [eptsdx(i, 1), eptsdx(i, 2)+1]);
        C = assembleMatC(C, elem, i, indKdx(i), iKupdx, upFlagdx, dataKdx, dataKupdxpos, dataKupdxneg, omega, 'dx');
    end

    % second, for bottom sides
    indKdy = 1 : k+1 : k^2;
    indKdx = 2 : k;
    for i = 1 : k-1
        % calc two dy quadrature
        % for left side
        dataKdyleft = linequadPhi(Mesh, PDE, Option, [ek(i), ek(1)], [ek(i), 0]);
        dataKupdyleftp = linequadPhi(Mesh, PDE, Option, [ek(i)+1, ek(1)], [ek(i)+1, 0]);
        dataKupdyleftn = linequadPhi(Mesh, PDE, Option, [ek(i)-1, ek(1)], [ek(i)-1, 0]);
        C = assembleMatC(C, elem, 4+i, indKdy(i), iKupdy, upFlagdy, dataKdyleft, dataKupdyleftp, dataKupdyleftn, omega, 'dy');
        % for right side
        dataKdyright = linequadPhi(Mesh, PDE, Option, [ek(i+1), 0], [ek(i+1), ek(1)]);  
        dataKupdyrightp = linequadPhi(Mesh, PDE, Option, [ek(i+1)+1, 0], [ek(i+1)+1, ek(1)]);        
        dataKupdyrightn = linequadPhi(Mesh, PDE, Option, [ek(i+1)-1, 0], [ek(i+1)-1, ek(1)]);
        C = assembleMatC(C, elem, 4+i, indKdy(i+1), iKupdy, upFlagdy, dataKdyright, dataKupdyrightp, dataKupdyrightn, omega, 'dy');
        % calc quadrature for dx
        dataKdx = linequadPhi(Mesh, PDE, Option, [ek(i+1), ek(1)], [ek(i), ek(1)]);
        dataKupdxpos = linequadPhi(Mesh, PDE, Option, [ek(i+1), ek(1)-1], [ek(i), ek(1)-1]);
        dataKupdxneg = linequadPhi(Mesh, PDE, Option, [ek(i+1), ek(1)+1], [ek(i), ek(1)+1]);
        C = assembleMatC(C, elem, 4+i, indKdx(i), iKupdx, upFlagdx, dataKdx, dataKupdxpos, dataKupdxneg, omega, 'dx');
    end

    % for right sides
    indKdy = k^2+1 : k*(k+1)-1;
    indKdx = k+1 : k+1 : k*(k+1);
    for i = 1 : k-1
        % calc dy quadrature
        dataKdy = linequadPhi(Mesh, PDE, Option, [ek(k), ek(i+1)], [ek(k), ek(i)]);
        dataKupdypos = linequadPhi(Mesh, PDE, Option, [ek(k)+1, ek(i+1)], [ek(k)+1, ek(i)]);
        dataKupdyneg = linequadPhi(Mesh, PDE, Option, [ek(k)-1, ek(i+1)], [ek(k)-1, ek(i)]);
        C = assembleMatC(C, elem, 4+k-1+i, indKdy(i), iKupdy, upFlagdy, dataKdy, dataKupdypos, dataKupdyneg, omega, 'dy');
        % calc two dx quadrature
        % for bottom side
        dataKdxbtt = linequadPhi(Mesh, PDE, Option, [ek(k), ek(i)], [1, ek(i)]);
        dataKupdxbttp = linequadPhi(Mesh, PDE, Option, [ek(k), ek(i)-1], [1, ek(i)-1]);
        dataKupdxbttn = linequadPhi(Mesh, PDE, Option, [ek(k), ek(i)+1], [1, ek(i)+1]);
        C = assembleMatC(C, elem, 4+k-1+i, indKdx(i), iKupdx, upFlagdx, dataKdxbtt, dataKupdxbttp, dataKupdxbttn, omega, 'dx');
        %for top side
        dataKdxtop = linequadPhi(Mesh, PDE, Option, [1, ek(i+1)], [ek(k), ek(i+1)]);        
        dataKupdxtopp = linequadPhi(Mesh, PDE, Option, [1, ek(i+1)-1], [ek(k), ek(i+1)-1]);        
        dataKupdxtopn = linequadPhi(Mesh, PDE, Option, [1, ek(i+1)+1], [ek(k), ek(i+1)+1]);
        C = assembleMatC(C, elem, 4+k-1+i, indKdx(i+1), iKupdx, upFlagdx, dataKdxtop, dataKupdxtopp, dataKupdxtopn, omega, 'dx');
    end

    % for top sides
    indKdy = k*(k+1) : -(k+1) : k+1;
    indKdx = k*(k+1)-1 : -1 : k^2+1;
    for i = 1 : k-1
        % calc dy quadrature
        % for right side
        dataKdyright = linequadPhi(Mesh, PDE, Option, [ek(k-i+1), ek(k)], [ek(k-i+1), 1]);
        dataKupdyrightp = linequadPhi(Mesh, PDE, Option,[ek(k-i+1)+1, ek(k)], [ek(k-i+1)+1, 1]);
        dataKupdyrightn = linequadPhi(Mesh, PDE, Option, [ek(k-i+1)-1, ek(k)], [ek(k-i+1)-1, 1]);
        C = assembleMatC(C, elem, 4+(k-1)*2+i, indKdy(i), iKupdy, upFlagdy, dataKdyright, dataKupdyrightp, dataKupdyrightn, omega, 'dy');
        % for left side
        dataKdyleft = linequadPhi(Mesh, PDE, Option, [ek(k-i), 1], [ek(k-i), ek(k)]);        
        dataKupdyleftp = linequadPhi(Mesh, PDE, Option, [ek(k-i)+1, 1], [ek(k-i)+1, ek(k)]);        
        dataKupdyleftn = linequadPhi(Mesh, PDE, Option, [ek(k-i)-1, 1], [ek(k-i)-1, ek(k)]);
        C = assembleMatC(C, elem, 4+(k-1)*2+i, indKdy(i+1), iKupdy, upFlagdy, dataKdyleft, dataKupdyleftp, dataKupdyleftn, omega, 'dy');
        % calc dx quadrature
        dataKdx = linequadPhi(Mesh, PDE, Option, [ek(k-i), ek(k)], [ek(k-i+1), ek(k)]);
        dataKupdxpos = linequadPhi(Mesh, PDE, Option, [ek(k-i), ek(k)-1], [ek(k-i+1), ek(k)-1]);
        dataKupdxneg = linequadPhi(Mesh, PDE, Option, [ek(k-i), ek(k)+1], [ek(k-i+1), ek(k)+1]);
        C = assembleMatC(C, elem, 4+(k-1)*2+i, indKdx(i), iKupdx, upFlagdx, dataKdx, dataKupdxpos, dataKupdxneg, omega, 'dx');
    end

    % for left sides
    indKdy = k : -1 : 2;
    indKdx = k^2 : -k : 1;
    for i = 1 : k-1
        % dy
        dataKdy = linequadPhi(Mesh, PDE, Option, [ek(1), ek(k-i)], [ek(1), ek(k-i+1)]);
        dataKupdypos = linequadPhi(Mesh, PDE, Option, [ek(1)+1, ek(k-i)], [ek(1)+1, ek(k-i+1)]);
        dataKupdyneg = linequadPhi(Mesh, PDE, Option, [ek(1)-1, ek(k-i)], [ek(1)-1, ek(k-i+1)]);
        C = assembleMatC(C, elem, 4+(k-1)*3+i, indKdy(i), iKupdy, upFlagdy, dataKdy, dataKupdypos, dataKupdyneg, omega, 'dy');
        % dx
        % for top side
        dataKdxtop = linequadPhi(Mesh, PDE, Option, [ek(1), ek(k-i+1)], [0, ek(k-i+1)]);
        dataKupdxtopp = linequadPhi(Mesh, PDE, Option, [ek(1), ek(k-i+1)-1], [0, ek(k-i+1)-1]);
        dataKupdxtopn = linequadPhi(Mesh, PDE, Option, [ek(1), ek(k-i+1)+1], [0, ek(k-i+1)+1]);
        C = assembleMatC(C, elem, 4+(k-1)*3+i, indKdx(i), iKupdx, upFlagdx, dataKdxtop, dataKupdxtopp, dataKupdxtopn, omega, 'dx');
        % for bottom side
        dataKdxbtt = linequadPhi(Mesh, PDE, Option, [0, ek(k-i)], [ek(1), ek(k-i)]);       
        dataKupdxbttp = linequadPhi(Mesh, PDE, Option, [0, ek(k-i)-1], [ek(1), ek(k-i)-1]);        
        dataKupdxbttn = linequadPhi(Mesh, PDE, Option, [0, ek(k-i)+1], [ek(1), ek(k-i)+1]);
        C = assembleMatC(C, elem, 4+(k-1)*3+i, indKdx(i+1), iKupdx, upFlagdx, dataKdxbtt, dataKupdxbttp, dataKupdxbttn, omega, 'dx');
    end

    % for interior nodes
    indKdy = reshape(1:k*(k+1), k+1, k);
    indKdy = indKdy(2:end-1, :);
    indKdx = reshape(1:k*(k+1), k+1, k)';
    indKdx = indKdx(:, 2:end-1);
    for i = 1 : k-1
        for j = 1 : k-1
            ind = (i - 1) * (k - 1) + j;
            % dy
            % for left side
            dataKdyleft = linequadPhi(Mesh, PDE, Option, [ek(j), ek(i+1)], [ek(j), ek(i)]);
            dataKupdyleftp = linequadPhi(Mesh, PDE, Option, [ek(j)+1, ek(i+1)], [ek(j)+1, ek(i)]);
            dataKupdyleftn = linequadPhi(Mesh, PDE, Option, [ek(j)-1, ek(i+1)], [ek(j)-1, ek(i)]);
            C = assembleMatC(C, elem, nv - ((k-1)^2 - ind), indKdy(i, j), iKupdy, upFlagdy, dataKdyleft, dataKupdyleftp, dataKupdyleftn, omega, 'dy');
            % for right side
            dataKdyright = linequadPhi(Mesh, PDE, Option, [ek(j+1), ek(i)], [ek(j+1), ek(i+1)]);            
            dataKupdyrightp = linequadPhi(Mesh, PDE, Option, [ek(j+1)+1, ek(i)], [ek(j+1)+1, ek(i+1)]);            
            dataKupdyrightn = linequadPhi(Mesh, PDE, Option, [ek(j+1)-1, ek(i)], [ek(j+1)-1, ek(i+1)]);
            C = assembleMatC(C, elem, nv - ((k-1)^2 - ind), indKdy(i, j+1), iKupdy, upFlagdy, dataKdyright, dataKupdyrightp, dataKupdyrightn, omega, 'dy');
            % dx
            % for bottom side
            dataKdxbtt = linequadPhi(Mesh, PDE, Option, [ek(j), ek(i)], [ek(j+1), ek(i)]);
            dataKupdxbttp = linequadPhi(Mesh, PDE, Option, [ek(j), ek(i)-1], [ek(j+1), ek(i)-1]);
            dataKupdxbttn = linequadPhi(Mesh, PDE, Option, [ek(j), ek(i)+1], [ek(j+1), ek(i)+1]);
            C = assembleMatC(C, elem, nv - ((k-1)^2 - ind), indKdx(i, j), iKupdx, upFlagdx, dataKdxbtt, dataKupdxbttp, dataKupdxbttn, omega, 'dx');
            % for top side
            dataKdxtop = linequadPhi(Mesh, PDE, Option, [ek(j+1), ek(i+1)], [ek(j), ek(i+1)]);            
            dataKupdxtopp = linequadPhi(Mesh, PDE, Option, [ek(j+1), ek(i+1)-1], [ek(j), ek(i+1)-1]);            
            dataKupdxtopn = linequadPhi(Mesh, PDE, Option, [ek(j+1), ek(i+1)+1], [ek(j), ek(i+1)+1]);
            C = assembleMatC(C, elem, nv - ((k-1)^2 - ind), indKdx(i+1, j), iKupdx, upFlagdx, dataKdxtop, dataKupdxtopp, dataKupdxtopn, omega, 'dx');
        end
    end

    if isfield(PDE, 'g_N')
        jj = elem(:);

        % for 4 vertices
        sptsdy = [0 ek(1); 1 0; 0 1; 1 ek(k)];
        eptsdy = [0 0; 1 ek(1); 0 ek(k); 1 1];
        sptsdx = [0 0; ek(k) 0; ek(1) 1; 1 1];
        eptsdx = [ek(1) 0; 1 0; 0 1; ek(k) 1];
        for i = 1 : 4
            iiPk = repmat(elem(:, i), nv, 1);
            CPkdy = linequadPhi(Mesh, PDE, Option, sptsdy(i, :), eptsdy(i, :));
            CPkdx = linequadPhi(Mesh, PDE, Option, sptsdx(i, :), eptsdx(i, :));
            C = C + sparse(iiPk, jj, CPkdy(:), Ndof, Ndof)...
                  - sparse(iiPk, jj, CPkdx(:), Ndof, Ndof);
        end

        for i = 1 : k-1
            % for bottom vertices
            iiPk = repmat(elem(:, 4+i), nv, 1);
            CPkdx = linequadPhi(Mesh, PDE, Option, [ek(i) 0], [ek(i+1) 0]);
            C = C - sparse(iiPk, jj, CPkdx(:), Ndof, Ndof);

            % for right vertices
            iiPk = repmat(elem(:, 4+k-1+i), nv, 1);
            CPkdy = linequadPhi(Mesh, PDE, Option, [1 ek(i)], [1 ek(i+1)]);
            C = C + sparse(iiPk, jj, CPkdy(:), Ndof, Ndof);

            % for top vertices
            iiPk = repmat(elem(:, 4+(k-1)*2+i), nv, 1);
            CPkdx = linequadPhi(Mesh, PDE, Option, [ek(k-i+1) 1], [ek(k-i) 1]);
            C = C - sparse(iiPk, jj, CPkdx(:), Ndof, Ndof);

            % for left vertices
            iiPk = repmat(elem(:, 4+(k-1)*3+i), nv, 1);
            CPkdy = linequadPhi(Mesh, PDE, Option, [0 ek(k-i+1)], [0 ek(k-i)]);
            C = C + sparse(iiPk, jj, CPkdy(:), Ndof, Ndof);
        end
    end
else
    return;
end

end

function C = assembleMatC(C, elem, indpoints, indside, iKup, upFlag, data, dataupp, dataupn, omega, direction)

nv = size(elem, 2);
Ndof = size(C, 1);
if strcmp(direction, 'dy')
    iiPkloc = elem(upFlag(:, indside) ==  0, indpoints);
    iiPkupp = elem(upFlag(:, indside) ==  1, indpoints);
    iiPkupn = elem(upFlag(:, indside) == -1, indpoints);
    iiPk = [iiPkloc; iiPkupp; iiPkupn];
    iiPk = repmat(iiPk, nv, 1);
    indK = iKup(upFlag(:, indside) == 0, indside);
    indKupp = iKup(upFlag(:, indside) == 1, indside);
    indKupn = iKup(upFlag(:, indside) == -1, indside);
    jjK = elem(indK, :);
    jjKupp = elem(indKupp, :);
    jjKupn = elem(indKupn, :);
    jjPkUp = [jjK; jjKupp; jjKupn];
    jjPkUp = jjPkUp(:);
    jjPkLoc = [elem(upFlag(:, indside) ==  0, :);...
               elem(upFlag(:, indside) ==  1, :);...
               elem(upFlag(:, indside) == -1, :)];
    jjPkLoc = jjPkLoc(:);
    dataK = data(indK, :);
    dataKupp = dataupp(indKupp, :);
    dataKupn = dataupn(indKupn, :);
    dataPkUp = [dataK; dataKupp; dataKupn];
    dataPkUp = dataPkUp(:);
    dataPkLoc = [data(upFlag(:, indside) ==  0, :);...
                 data(upFlag(:, indside) ==  1, :);...
                 data(upFlag(:, indside) == -1, :)];
    dataPkLoc = dataPkLoc(:);
    C = C + sparse(iiPk, jjPkUp, omega * dataPkUp, Ndof, Ndof)...
        + sparse(iiPk, jjPkLoc, (1 - omega) * dataPkLoc, Ndof, Ndof);
elseif strcmp(direction, 'dx')
    iiPkloc = elem(upFlag(:, indside) ==  0, indpoints);
    iiPkupp = elem(upFlag(:, indside) == -1, indpoints);
    iiPkupn = elem(upFlag(:, indside) ==  1, indpoints);
    iiPk = [iiPkloc; iiPkupp; iiPkupn];
    iiPk = repmat(iiPk, nv, 1);
    indK = iKup(upFlag(:, indside) == 0, indside);
    indKupp = iKup(upFlag(:, indside) == -1, indside);
    indKupn = iKup(upFlag(:, indside) == 1, indside);
    jjK = elem(indK, :);
    jjKupp = elem(indKupp, :);
    jjKupn = elem(indKupn, :);
    jjPkUp = [jjK; jjKupp; jjKupn];
    jjPkUp = jjPkUp(:);
    jjPkLoc = [elem(upFlag(:, indside) ==  0, :);...
               elem(upFlag(:, indside) == -1, :);...
               elem(upFlag(:, indside) ==  1, :)];
    jjPkLoc = jjPkLoc(:);
    dataK = data(indK, :);
    dataKupp = dataupp(indKupp, :);
    dataKupn = dataupn(indKupn, :);
    dataPkUp = [dataK; dataKupp; dataKupn];
    dataPkUp = dataPkUp(:);
    dataPkLoc = [data(upFlag(:, indside) ==  0, :);...
                 data(upFlag(:, indside) == -1, :);...
                 data(upFlag(:, indside) ==  1, :)];
    dataPkLoc = dataPkLoc(:);
    C = C - sparse(iiPk, jjPkUp, omega * dataPkUp, Ndof, Ndof)...
        - sparse(iiPk, jjPkLoc, (1 - omega) * dataPkLoc, Ndof, Ndof);
else
    error("Wrong for direction!!!");
end

end

% function [iKupdy, iKupdx, upFlagdy, upFlagdx] = getAllUpInfo(Mesh, PDE, Option)
% ek = Mesh.ek;
% k = Option.nQk;
% NT = size(Mesh.elem, 1);
% % set initial value
% iKupdy = repmat((1:NT)', 1, k*(k+1));
% iKupdx = repmat((1:NT)', 1, k*(k+1));
% upFlagdy = zeros(NT, k*(k+1));
% upFlagdx = zeros(NT, k*(k+1));
% 
% % calc line quadrature of convection velocity $\bm{beta}$
% fixedpts = [0; ek; 1];
% quadBetady = zeros(NT, k*(k+1));
% quadBetadx = zeros(NT, k*(k+1));
% for i = 1 : k
%     for j = 1 : k+1
%         ind = (i - 1) * (k + 1) + j;
%         quadBetady(:, ind) =  linequadBeta(Mesh, PDE, Option, [ek(i), fixedpts(j)], [ek(i), fixedpts(j+1)]);
%         quadBetadx(:, ind) = -linequadBeta(Mesh, PDE, Option, [fixedpts(j), ek(i)], [fixedpts(j+1), ek(i)]);
%     end
% end
% 
% % output results by the positive or negative of above line quadrature
% % index of element
% indelem = reshape(1:NT, sqrt(NT), sqrt(NT));
% indelemdypos = [indelem(:, 1), indelem(:, 1:end-1)]; indelemdypos = indelemdypos(:);
% indelemdyneg = [indelem(:, 2:end), indelem(:, end)]; indelemdyneg = indelemdyneg(:);
% indelemdxpos = [indelem(2:end, :); indelem(end, :)]; indelemdxpos = indelemdxpos(:);
% indelemdxneg = [indelem(1, :); indelem(1:end-1, :)]; indelemdxneg = indelemdxneg(:);
% % flag -1 0 1
% indFlag = ones(size(indelem, 1), size(indelem, 2));
% indFlagdypos = [zeros(size(indelem, 1), 1), indFlag(:, 1:end-1)]; indFlagdypos = indFlagdypos(:);
% indFlagdyneg = [-indFlag(:, 2:end), zeros(size(indelem, 1), 1)]; indFlagdyneg = indFlagdyneg(:);
% indFlagdxpos = [-indFlag(2:end, :); zeros(1, size(indelem, 2))]; indFlagdxpos = indFlagdxpos(:);
% indFlagdxneg = [zeros(1, size(indelem, 2)); indFlag(1:end-1, :)]; indFlagdxneg = indFlagdxneg(:);
% 
% for i = 1 : k
%     for j = 1 : k+1
%         ind = (i - 1) * (k + 1) + j;
%         % for dy
%         iidy = find(quadBetady(:, ind) > 0);
%         iKupdy(iidy, ind) = indelemdypos(iidy);
%         upFlagdy(iidy, ind) = indFlagdypos(iidy);
%         iidy = find(quadBetady(:, ind) < 0);
%         iKupdy(iidy, ind) = indelemdyneg(iidy);
%         upFlagdy(iidy, ind) = indFlagdyneg(iidy);
%         % for dx
%         iidx = find(quadBetadx(:, ind) < 0);
%         iKupdx(iidx, ind) = indelemdxneg(iidx);
%         upFlagdx(iidx, ind) = indFlagdxneg(iidx);
%         iidx = find(quadBetadx(:, ind) > 0);
%         iKupdx(iidx, ind) = indelemdxpos(iidx);
%         upFlagdx(iidx, ind) = indFlagdxpos(iidx);
%     end
% end
% 
% end

function [iKupdy, iKupdx, upFlagdy, upFlagdx] = getUpwindInfo(Mesh, PDE, Option)
% get index of upwind element which storge in iKupdy and iKupdx
% and get the flag of upwind element
% 0 represents the current element for all directions
% 1 represents left upwind element for dy, below upwind element for dx
% -1 represents right upwind element for dy, above upwind element for dx

ek = Mesh.ek;
k = Option.nQk;
NT = size(Mesh.elem, 1);
% set initial value
iKupdy = repmat((1:NT)', 1, k*(k+1));
iKupdx = repmat((1:NT)', 1, k*(k+1));
upFlagdy = zeros(NT, k*(k+1));
upFlagdx = zeros(NT, k*(k+1));

% calc line quadrature of convection velocity $\bm{beta}$
points = [0; ek; 1];
if k == 1
    quadBetady = zeros(NT, 2);
    quadBetadx = zeros(NT, 2);
    quadBetady(:, 1) = linequadBeta(Mesh, PDE, Option, [ek(1), points(1)], [ek(1), points(2)]);
    quadBetady(:, 2) = linequadBeta(Mesh, PDE, Option, [ek(1), points(2)], [ek(1), points(3)]);
    quadBetadx(:, 1) = -linequadBeta(Mesh, PDE, Option, [points(1), ek(1)], [points(2), ek(1)]);
    quadBetadx(:, 2) = -linequadBeta(Mesh, PDE, Option, [points(2), ek(1)], [points(3), ek(1)]);
else
    quadBetady = zeros(NT, 2*(k+1));
    quadBetadx = zeros(NT, 2*(k+1));
    for i = 1 : k+1
        quadBetady(:, i) = linequadBeta(Mesh, PDE, Option, [ek(1), points(i)], [ek(1), points(i+1)]);
        quadBetady(:, k+1+i) = linequadBeta(Mesh, PDE, Option, [ek(k), points(i)], [ek(k), points(i+1)]);
        quadBetadx(:, i) = -linequadBeta(Mesh, PDE, Option, [points(i), ek(1)], [points(i+1), ek(1)]);
        quadBetadx(:, k+1+i) = -linequadBeta(Mesh, PDE, Option, [points(i), ek(k)], [points(i+1), ek(k)]);
    end
end

% output results by the positive or negative of line quadrature
indelem = reshape(1:NT, sqrt(NT), sqrt(NT));
indelemdypos = [indelem(:, 1), indelem(:, 1:end-1)]; indelemdypos = indelemdypos(:);
indelemdyneg = [indelem(:, 2:end), indelem(:, end)]; indelemdyneg = indelemdyneg(:);
indelemdxpos = [indelem(2:end, :); indelem(end, :)]; indelemdxpos = indelemdxpos(:);
indelemdxneg = [indelem(1, :); indelem(1:end-1, :)]; indelemdxneg = indelemdxneg(:);

indFlag = ones(size(indelem, 1), size(indelem, 2));
indFlagdypos = [zeros(size(indelem, 1), 1), indFlag(:, 1:end-1)]; indFlagdypos = indFlagdypos(:);
indFlagdyneg = [-indFlag(:, 2:end), zeros(size(indelem, 1), 1)]; indFlagdyneg = indFlagdyneg(:);
indFlagdxpos = [-indFlag(2:end, :); zeros(1, size(indelem, 2))]; indFlagdxpos = indFlagdxpos(:);
indFlagdxneg = [zeros(1, size(indelem, 2)); indFlag(1:end-1, :)]; indFlagdxneg = indFlagdxneg(:);

if k == 1
    for i = 1 : 2
        iidy = find(quadBetady(:, i) > 0);
        iKupdy(iidy, i) = indelemdypos(iidy);
        upFlagdy(iidy, i) = indFlagdypos(iidy);
        iidy = find(quadBetady(:, i) < 0);
        iKupdy(iidy, i) = indelemdyneg(iidy);
        upFlagdy(iidy, i) = indFlagdyneg(iidy);
    
        iidx = find(quadBetadx(:, i) < 0);
        iKupdx(iidx, i) = indelemdxneg(iidx);
        upFlagdx(iidx, i) = indFlagdxneg(iidx);
        iidx = find(quadBetadx(:, i) > 0);
        iKupdx(iidx, i) = indelemdxpos(iidx);
        upFlagdx(iidx, i) = indFlagdxpos(iidx);
    end
else
    for i = 1 : k+1
        iidy = find(quadBetady(:, i) > 0);
        iKupdy(iidy, i) = indelemdypos(iidy);
        upFlagdy(iidy, i) = indFlagdypos(iidy);
        iidy = find(quadBetady(:, k+1+i) < 0);
        iKupdy(iidy, end - (k+1) + i) = indelemdyneg(iidy);
        upFlagdy(iidy, end - (k+1) + i) = indFlagdyneg(iidy);

        iidx = find(quadBetadx(:, i) < 0);
        iKupdx(iidx, i) = indelemdxneg(iidx);
        upFlagdx(iidx, i) = indFlagdxneg(iidx);
        iidx = find(quadBetadx(:, k+1+i) > 0);
        iKupdx(iidx, end - (k+1) + i) = indelemdxpos(iidx);
        upFlagdx(iidx, end - (k+1) + i) = indFlagdxpos(iidx);
    end
end

end

function result = linequadBeta(Mesh, PDE, Option, spts, epts)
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
        [FKQ, Jxieta, ~] = generateBilinearMapping(Mesh, xi, eta);
        betav = PDE.beta(FKQ);
        result = result + Jeta * Gwts(i) * betav(:, 1) .* Jxieta.J22;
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
        [FKQ, Jxieta, ~] = generateBilinearMapping(Mesh, xi, eta);
        betav = PDE.beta(FKQ);
        result = result + Jxi * Gwts(i) * betav(:, 2) .* Jxieta.J11;
    end
    if x1 > x2
        result = -result;
    end
end
end

function result = linequadPhi(Mesh, PDE, Option, spts, epts)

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
        phi = generateReferenceBasis([xi, eta], Option.nQk, Mesh.meshType);
        [FKQ, Jxieta, ~] = generateBilinearMapping(Mesh, xi, eta);
        betav = PDE.beta(FKQ);
        result = result + Jeta * Gwts(i) * betav(:, 1) .* phi .* Jxieta.J22;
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
        phi = generateReferenceBasis([xi, eta], Option.nQk, Mesh.meshType);
        [FKQ, Jxieta, ~] = generateBilinearMapping(Mesh, xi, eta);
        betav = PDE.beta(FKQ);
        result = result + Jxi * Gwts(i) * betav(:, 2) .* phi .* Jxieta.J11;
    end
    if x1 > x2
        result = -result;
    end
end

end
