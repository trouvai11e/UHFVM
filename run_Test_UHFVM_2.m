% internal layer example
clear
close all
clc
format long

Option.square = [0, 1, 0, 1];
Option.partitionType = 'LG';
Option.maxIt = 4;
Option.omega = 1;
NQk = [1, 2, 4];
epsilon = 1e-8;
N = [128, 64, 32];

for k = 1 : length(NQk)
    Option.nQk = NQk(k);
    Option.quadOrder = 2 * Option.nQk - 1;    
    filename = ['./data/UHFVM_2_Q', num2str(Option.nQk), '_N_', num2str(N(k)), '.mat'];
    if ~isfile(filename)
        PDE = PDEdataGen(epsilon);
        Mesh = generateRectangleMesh(Option, 1/N(k));
        uh = fvemQkSolver(Mesh, PDE, Option);
        save(filename, "uh", "Mesh");
    end
end

% plot figures
load("data\UHFVM_2_Q1_N_128.mat", "uh", "Mesh");
uhQ1 = uh;
MeshQ1 = Mesh;
load("data\UHFVM_2_Q2_N_64.mat", "uh", "Mesh");
uhQ2 = uh;
MeshQ2 = Mesh;
load("data\UHFVM_2_Q4_N_32.mat", "uh", "Mesh");
uhQ4 = uh;
MeshQ4 = Mesh;
clear uh Mesh;

figure;
layout = tiledlayout(1, 3);
title(layout, '内部层测试');

nexttile;
X = reshape(MeshQ1.node(:, 1), sqrt(length(MeshQ1.node(:, 1))), []);
Y = reshape(MeshQ1.node(:, 2), sqrt(length(MeshQ1.node(:, 2))), []);
U = reshape(uhQ1, size(X, 1), []);
mesh(X, Y, U, 'FaceColor', 'flat');
colormap jet;
box on;
xticks([0, 0.5, 1]);
xticklabels({'0', '0.5', '1'});
yticks([0, 0.5, 1]);
yticklabels({'0', '0.5', '1'});
zticks([0, 0.5, 1]);
zticklabels({'0', '0.5', '1'});
view([37.5 30])
zlim([-0.086, 1.085])
title('$k=1$', 'Interpreter', 'latex', 'FontSize', 14)

nexttile;
X = reshape(MeshQ2.node(:, 1), sqrt(length(MeshQ2.node(:, 1))), []);
Y = reshape(MeshQ2.node(:, 2), sqrt(length(MeshQ2.node(:, 2))), []);
U = reshape(uhQ2, size(X, 1), []);
mesh(X, Y, U, 'FaceColor', 'flat');
colormap jet;
box on;
xticks([0, 0.5, 1]);
xticklabels({'0', '0.5', '1'});
yticks([0, 0.5, 1]);
yticklabels({'0', '0.5', '1'});
zticks([0, 0.5, 1]);
zticklabels({'0', '0.5', '1'});
view([37.5 30])
zlim([-0.034, 1.034])
title('$k=2$', 'Interpreter', 'latex', 'FontSize', 14)

nexttile;
X = reshape(MeshQ4.node(:, 1), sqrt(length(MeshQ4.node(:, 1))), []);
Y = reshape(MeshQ4.node(:, 2), sqrt(length(MeshQ4.node(:, 2))), []);
U = reshape(uhQ4, size(X, 1), []);
mesh(X, Y, U, 'FaceColor', 'flat');
colormap jet;
box on;
xticks([0, 0.5, 1]);
xticklabels({'0', '0.5', '1'});
yticks([0, 0.5, 1]);
yticklabels({'0', '0.5', '1'});
zticks([0, 0.5, 1]);
zticklabels({'0', '0.5', '1'});
view([37.5 30])
zlim([-0.01, 1.01])
title('$k=4$', 'Interpreter', 'latex', 'FontSize', 14)

function PDE = PDEdataGen(epsilon)
% internal layer (for Qk)

PDE = struct('epsilon', epsilon, 'alpha', @alpha, 'beta', @beta, 'f', @f, 'g_D', @g_D);
PDE.bdSettingCell = {'Dirichlet'};

    function result = alpha(p)
        % diffusion tensor
        x = p(:, 1);
        y = p(:, 2);
        alpha11 = ones(length(x), 1);
        alpha12 = zeros(length(x), 1);
        alpha21 = zeros(length(y), 1);
        alpha22 = ones(length(y), 1);
        result = epsilon * [alpha11, alpha12, alpha21, alpha22];
    end

    function result = beta(p)
        % Only one of the function beta and the vector b can appear. 
        x = p(:, 1);
        y = p(:, 2);
        beta1 = ones(length(x), 1);
        beta2 = zeros(length(y), 1);
        result = [beta1, beta2];
    end

    function result = f(p)
        x = p(:, 1);
        y = p(:, 2);
        cond1 = x >= 0.25 & x <= 0.75;
        cond2 = y >= 0.25 & y <= 0.75;
        cond = cond1 & cond2;
        result = zeros(length(y), 1);
        result(cond) = 16 * (1 - 2 * x(cond));
    end

    function result = g_D(p)
        result = zeros(size(p, 1), 1);
    end

end