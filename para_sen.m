% 自动调整参数并输出9种配置结果的实验脚本 (特定函数子集版)
clc; clear;

% 初始化基础变量
nPop = 30;          % 种群规模
Max_iter = 500;     % 最大迭代次数
dim = 30;           % 问题维度
runs = 30;          % 每个函数重复运行次数

% 指定要测试的函数集合
func_list = [1,3,5,8,10,19,22,24,28,30];
num_sel_funcs = length(func_list);

% 1. 自动生成 9 种参数配置组合 (alpha 和 lambda 的 3x3 矩阵)
alphas = [0.3, 0.6, 0.9];
lambdas = [1, 2, 3];
configs = [];
for l = lambdas
    for a = alphas
        configs = [configs; a, l];
    end
end
num_configs = size(configs, 1);

% 2. 结果矩阵初始化 (按选中函数数量 x 配置数量)
MeanResults = zeros(num_sel_funcs, num_configs);
StdResults = zeros(num_sel_funcs, num_configs);
RankResults = zeros(num_sel_funcs, num_configs);

% 3. 主循环：遍历选定的函数
for idx = 1:num_sel_funcs
    Function_name = func_list(idx);
    
    % 获取函数边界与句柄
    [lb, ub, dim, fobj] = Get_Functions_cec2017(Function_name, dim);
    
    % 存储当前函数下多次运行的结果
    BestAll = zeros(runs, num_configs);
    
    for run = 1:runs
        % 遍历 9 种不同的参数配置
        for c_idx = 1:num_configs
            current_alpha = configs(c_idx, 1);
            current_lambda = configs(c_idx, 2);
            
            % 调用修改后的 ALA 算法
            [Best_score, ~, ~] = DALA_para_sense(nPop, Max_iter, lb, ub, dim, fobj, current_alpha, current_lambda);
            
            BestAll(run, c_idx) = Best_score;
        end
    end
    
    % 4. 计算当前函数的均值和标准差
    MeanResults(idx, :) = mean(BestAll, 1);
    StdResults(idx, :) = std(BestAll, 0, 1);
    
    % 5. 计算当前函数下 9 种配置的排名 (升序排列，越小越好)
    [~, sort_idx] = sort(MeanResults(idx, :));
    temp_rank = zeros(1, num_configs);
    temp_rank(sort_idx) = 1:num_configs;
    RankResults(idx, :) = temp_rank;
    
    fprintf('函数 F%d 测试完成...\n', Function_name);
end

% 6. 计算所有选定函数的平均排名与最终综合排名
Average_Rank = mean(RankResults, 1);
[~, final_sort_idx] = sort(Average_Rank);
Final_Rank = zeros(1, num_configs);
Final_Rank(final_sort_idx) = 1:num_configs;

% 7. 打印输出类似 Table 2 的结果
fprintf('\n=============================== 参数敏感性实验结果 ===============================\n');
fprintf('Func\tMetric\t');
for c_idx = 1:num_configs
    fprintf('a=%.1f, l=%d\t', configs(c_idx, 1), configs(c_idx, 2));
end
fprintf('\n');

for idx = 1:num_sel_funcs
    Function_name = func_list(idx);
    fprintf('F%d\tAvg\t', Function_name); fprintf('%.2E\t', MeanResults(idx, :)); fprintf('\n');
    fprintf('\tStd\t'); fprintf('%.2E\t', StdResults(idx, :)); fprintf('\n');
    fprintf('\tRank\t'); fprintf('%d\t\t', RankResults(idx, :)); fprintf('\n');
end
fprintf('----------------------------------------------------------------------------------\n');
fprintf('Average rank\t'); fprintf('%.3f\t\t', Average_Rank); fprintf('\n');
fprintf('Final rank\t'); fprintf('%d\t\t', Final_Rank); fprintf('\n');