clc;
clear;
close all;

%% 参数设置
nPop = 30;          % 种群规模
Max_iter = 500;     % 最大迭代次数
dim = 20;           % 问题维度
runs = 30;          % 每个函数重复运行次数
num_func = 10;
num_algos = 9;
algoNames = {'DALA','ALA','MVO','PSO','GWO','SSA','ABC','EALA','MsIALA'};

% 结果矩阵初始化
MeanResults = zeros(num_func, num_algos);
StdResults = zeros(num_func, num_algos);

%% 主循环：遍历函数
for Function_name = 1:num_func
    % 获取函数边界与句柄
    [lb, ub, dim, fobj] = Get_Functions_cec2020(Function_name, dim);

    % 存储多次运行结果
    BestAll = zeros(runs, num_algos);
    CurveAll = zeros(Max_iter, num_algos);

    for run = 1:runs
        index = 1;

        % DALA
        [Best_score, ~, cg_curve] = DALA(nPop, Max_iter, lb, ub, dim, fobj);
        BestAll(run, index) = Best_score;
        CurveAll(:, index) = CurveAll(:, index) + cg_curve(:);
        index = index + 1;

        % ALA
        [Best_score, ~, cg_curve] = ALA(nPop, Max_iter, lb, ub, dim, fobj);
        BestAll(run, index) = Best_score;
        CurveAll(:, index) = CurveAll(:, index) + cg_curve(:);
        index = index + 1;

%         % dhole
%         [Best_score, ~, cg_curve] = dhole(nPop, Max_iter, lb, ub, dim, fobj);
%         BestAll(run, index) = Best_score;
%         CurveAll(:, index) = CurveAll(:, index) + cg_curve(:);
%         index = index + 1;
% 
%         % DMOA
% %         [Best_score, ~, cg_curve] = DMOA(nPop, Max_iter, ub, lb, dim, fobj);
%         [Best_score, ~, cg_curve] = DMOA(nPop, Max_iter, lb, ub, dim, fobj);
%         BestAll(run, index) = Best_score;
%         CurveAll(:, index) = CurveAll(:, index) + cg_curve(:);
%         index = index + 1;

        % MVO
        [Best_score, ~, cg_curve] = MVO(nPop, Max_iter, lb, ub, dim, fobj);
        BestAll(run, index) = Best_score;
        CurveAll(:, index) = CurveAll(:, index) + cg_curve(:);
        index = index + 1;

        % PSO
        [Best_score, ~, cg_curve] = PSO(nPop, Max_iter, lb, ub, dim, fobj);
        BestAll(run, index) = Best_score;
        CurveAll(:, index) = CurveAll(:, index) + cg_curve(:);
        index = index + 1;

        % GWO
        [Best_score, ~, cg_curve] = GWO(nPop, Max_iter, lb, ub, dim, fobj);
        BestAll(run, index) = Best_score;
        CurveAll(:, index) = CurveAll(:, index) + cg_curve(:);
        index = index + 1;

        % SSA
        [Best_score, ~, cg_curve] = SSA(nPop, Max_iter, lb, ub, dim, fobj);
        BestAll(run, index) = Best_score;
        CurveAll(:, index) = CurveAll(:, index) + cg_curve(:);
        index = index + 1;

        % ABC
        [Best_score, ~, cg_curve] = ABC(nPop, Max_iter, lb, ub, dim, fobj);
        BestAll(run, index) = Best_score;
        CurveAll(:, index) = CurveAll(:, index) + cg_curve(:);
        index = index + 1;

        % EALA
        [Best_score, ~, cg_curve] = EALA(nPop, Max_iter, lb, ub, dim, fobj);
        BestAll(run, index) = Best_score;
        CurveAll(:, index) = CurveAll(:, index) + cg_curve(:);
        index = index + 1;

        % MsIALA
        [Best_score, ~, cg_curve] = MsIALA(nPop, Max_iter, lb, ub, dim, fobj);
        BestAll(run, index) = Best_score;
        CurveAll(:, index) = CurveAll(:, index) + cg_curve(:);
        index = index + 1;
    end


    % 计算平均值与标准差
    MeanCosts = mean(BestAll, 1);
    StdCosts = std(BestAll, 0, 1);

    MeanResults(Function_name, :) = MeanCosts;
    StdResults(Function_name, :) = StdCosts;

    % 输出当前函数结果
    fprintf('Function F%02d:\n', Function_name);
    fprintf('  Mean Fitness: ');
    fprintf('%s ', sprintf('%s=%.3e, ', algoNames{:}, MeanCosts));
    fprintf('\n  Std Dev     : ');
    fprintf('%s ', sprintf('%.2e ', StdCosts));
    fprintf('\n\n');

    % 平均收敛曲线图
    figure('Name', ['Function F' num2str(Function_name)], 'NumberTitle', 'off');
    cmap = [ 0.0000 0.4470 0.7410;   % 1 蓝
         0.8500 0.3250 0.0980;   % 2 橙
         0.9290 0.6940 0.1250;   % 3 黄
         0.4940 0.1840 0.5560;   % 4 紫
         0.4660 0.6740 0.1880;   % 5 绿
         0.3010 0.7450 0.9330;   % 6 浅蓝
         0.6350 0.0780 0.1840;   % 7 暗红
         0.0000 0.0000 0.0000;   % 8 黑   ← 新增
         0.7500 0.0000 0.7500 ]; % 9 品红 ← 新增;                 % 9 色，避免循环撞色
    h = semilogy(CurveAll / runs, 'LineWidth', 1.5);
    for i = 1:num_algos
        h(i).Color = cmap(i,:);              % 逐条指定
    end
    grid on;
    xlabel('Iteration');
    ylabel('Best Fitness');

    legend(algoNames, 'Location', 'northeast');
    title(['Mean Convergence Curve - CEC2017 F' num2str(Function_name)]);
    save_fig_tif_pdf(gcf, sprintf('CEC2020_F%02d', Function_name), fullfile(pwd, 'figures', 'CEC2020'));


    AllBestAll{Function_name} = BestAll;  % 保存每个函数的30组运行数据
end

%% 汇总输出
disp('===== Mean Fitness Summary (F1~F30) =====');
disp(array2table(MeanResults, 'VariableNames', algoNames, ...
    'RowNames', arrayfun(@(x) ['F' num2str(x)], 1:num_func, 'UniformOutput', false)));

disp('===== Standard Deviation Summary (F1~F30) =====');
disp(array2table(StdResults, 'VariableNames', algoNames, ...
    'RowNames', arrayfun(@(x) ['F' num2str(x)], 1:num_func, 'UniformOutput', false)));


% 添加Wilcoxon检验统计输出
fprintf('\n===== Wilcoxon Test Results =====\n');

reference_index = 1;  % 假设 DALA 为参考算法（你可以改为任意 1~7）
sign_matrix = zeros(num_func, num_algos);  % +1: 胜, -1: 负, 0: 无显著差异
p_matrix = ones(num_func, num_algos);      % p值记录矩阵

for f = 1:num_func
    ref_data = AllBestAll{f}(:, reference_index);
    for j = 1:num_algos
        if j == reference_index
            continue;
        end
        target_data = AllBestAll{f}(:, j);
        [p, h] = signrank(ref_data, target_data);  % Wilcoxon signed-rank test
        p_matrix(f, j) = p;

        if h == 1
            if median(ref_data) < median(target_data)
                sign_matrix(f, j) = 1;  % DALA更优
            else
                sign_matrix(f, j) = -1; % 目标算法更优
            end
        end
    end
end

% 输出结果表格
fprintf('\nFunction-wise Wilcoxon p-values (vs %s):\n', algoNames{reference_index});
disp(array2table(p_matrix, 'VariableNames', algoNames, ...
    'RowNames', arrayfun(@(x) sprintf('F%02d', x), 1:num_func, 'UniformOutput', false)));

% 统计胜/平/负次数
sign_counts = [sum(sign_matrix == 1); sum(sign_matrix == 0); sum(sign_matrix == -1)];
fprintf('\n+ / = / - counts (vs %s): %d / %d / %d\n', ...
    algoNames{reference_index}, sign_counts(1), sign_counts(2), sign_counts(3));

