clc;clear;close all
% type = 1 ：  Pressure vessel design problem
% type = 2 ：  Three-bar truss design problem
% type = 3 ：  Welded beam design problem
% type = 4 ：  Gear train design problem
% type = 5 ：  Step-cone pulley problem


nPop=30; % 种群数
Max_iter=500; % 最大迭代次数
% 设置运行次数
num_runs = 30;

for type = 1:5     
    [lb, ub, dim, fobj] = Engineering_Problems(type);
    
    % 初始化结果存储结构
    algorithms = {"GWO", "DOA", "PSO2", "MVO", "DMOA", "ALA", "DALA", "SSA", "ABC"};
    num_algorithms = length(algorithms);
    
    % 为每个算法创建存储结构
    all_best_scores = zeros(num_runs, num_algorithms);
    all_best_solutions = cell(num_runs, num_algorithms);
    all_convergence_curves = cell(num_runs, num_algorithms);
    all_runtimes = zeros(num_runs, num_algorithms);
    
    %% 运行30次
    for run = 1:num_runs
        fprintf('\n=== 问题 %d, 第 %d/%d 次运行 ===\n', type, run, num_runs);
        
        index = 1;
        
        % GWO
        tic
        [Best_score, Best_x, cg_curve] = GWO(nPop, Max_iter, lb, ub, dim, fobj);
        all_best_scores(run, index) = Best_score;
        all_best_solutions{run, index} = Best_x;
        all_convergence_curves{run, index} = cg_curve;
        all_runtimes(run, index) = toc;
        index = index + 1;
        
        % DOA
        tic
        [Best_score, Best_x, cg_curve] = dhole(nPop, Max_iter, lb, ub, dim, fobj);
        all_best_scores(run, index) = Best_score;
        all_best_solutions{run, index} = Best_x;
        all_convergence_curves{run, index} = cg_curve;
        all_runtimes(run, index) = toc;
        index = index + 1;
        
        % PSO
        tic
        [Best_score, Best_x, cg_curve] = PSO2(nPop, Max_iter, lb, ub, dim, fobj);
        all_best_scores(run, index) = Best_score;
        all_best_solutions{run, index} = Best_x;
        all_convergence_curves{run, index} = cg_curve;
        all_runtimes(run, index) = toc;
        index = index + 1;
        
        % MVO
        tic
        [Best_score, Best_x, cg_curve] = MVO(nPop, Max_iter, lb, ub, dim, fobj);
        all_best_scores(run, index) = Best_score;
        all_best_solutions{run, index} = Best_x;
        all_convergence_curves{run, index} = cg_curve;
        all_runtimes(run, index) = toc;
        index = index + 1;
        
        % DMOA
        tic
        [Best_score, Best_x, cg_curve] = DMOA(nPop, Max_iter, lb, ub, dim, fobj);
        all_best_scores(run, index) = Best_score;
        all_best_solutions{run, index} = Best_x;
        all_convergence_curves{run, index} = cg_curve;
        all_runtimes(run, index) = toc;
        index = index + 1;
        
        % ALA
        tic
        [Best_score, Best_x, cg_curve] = ALA(nPop, Max_iter, lb, ub, dim, fobj);
        all_best_scores(run, index) = Best_score;
        all_best_solutions{run, index} = Best_x;
        all_convergence_curves{run, index} = cg_curve;
        all_runtimes(run, index) = toc;
        index = index + 1;
        
        % DALA
        tic
        [Best_score, Best_x, cg_curve] = DALA(nPop, Max_iter, lb, ub, dim, fobj);
        all_best_scores(run, index) = Best_score;
        all_best_solutions{run, index} = Best_x;
        all_convergence_curves{run, index} = cg_curve;
        all_runtimes(run, index) = toc;
        index = index + 1;
        
        % SSA
        tic
        [Best_score, Best_x, cg_curve] = SSA(nPop, Max_iter, lb, ub, dim, fobj);
        all_best_scores(run, index) = Best_score;
        all_best_solutions{run, index} = Best_x;
        all_convergence_curves{run, index} = cg_curve;
        all_runtimes(run, index) = toc;
        index = index + 1;
        
        % ABC
        tic
        [Best_score, Best_x, cg_curve] = ABC(nPop, Max_iter, lb, ub, dim, fobj);
        all_best_scores(run, index) = Best_score;
        all_best_solutions{run, index} = Best_x;
        all_convergence_curves{run, index} = cg_curve;
        all_runtimes(run, index) = toc;
    end
    
    %% 计算统计结果
    fprintf('\n======= 问题 %d 统计结果 (30次运行平均) =======\n', type);
    
    mean_convergence = cell(1, num_algorithms);
    std_convergence = cell(1, num_algorithms);
    
    for i = 1:num_algorithms
        % 计算平均值和标准差
        mean_best = mean(all_best_scores(:, i));
        std_best = std(all_best_scores(:, i));
        mean_time = mean(all_runtimes(:, i));
        std_time = std(all_runtimes(:, i));
        
        % 找到最佳解
        [min_score, min_idx] = min(all_best_scores(:, i));
        best_solution = all_best_solutions{min_idx, i};
        
        % 计算平均收敛曲线
        all_curves = all_convergence_curves(:, i);
        curve_length = min(cellfun(@length, all_curves));
        trimmed_curves = cellfun(@(x) x(1:curve_length), all_curves, 'UniformOutput', false);
        mean_curve = mean(cell2mat(trimmed_curves), 1);
        std_curve = std(cell2mat(trimmed_curves), 0, 1);
        
        mean_convergence{i} = mean_curve;
        std_convergence{i} = std_curve;
        
        fprintf('【%s】\n', algorithms{i});
        fprintf('  平均最优值：%.6e ± %.6e\n', mean_best, std_best);
        fprintf('  最佳运行结果：%.6e\n', min_score);
        fprintf('  平均运行时间：%.2f ± %.2f 秒\n', mean_time, std_time);
        fprintf('  最佳解：[');
        fprintf('%.4f ', best_solution);
        fprintf(']\n\n');
    end
    
    %% 绘制平均收敛曲线
    figure('Position', [400, 200, 600, 400]);
    colors = lines(num_algorithms);
    
    for i = 1:num_algorithms
        curve = mean_convergence{i};
        curve_std = std_convergence{i};
        
        % 绘制平均曲线
        semilogy(1:length(curve), curve, 'LineWidth', 2, 'Color', colors(i, :), ...
                 'DisplayName', algorithms{i});
        hold on;
        
        % 添加标准差区域（可选）
        % fill([1:length(curve), length(curve):-1:1], ...
        %      [curve + curve_std, fliplr(curve - curve_std)], ...
        %      colors(i, :), 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    end
    
    title(sprintf('问题 %d - 平均收敛曲线 (30次运行)', type));
    xlabel('迭代次数');
    ylabel('最佳适应度值');
    legend('show');
    grid on;
    box on;
    save_fig_tif_pdf(gcf, sprintf('Problem_%d', type), fullfile(pwd, 'figures', 'Engineering'));
    
    %% 保存结果（可选）
    results(type).type = type;
    results(type).algorithms = algorithms;
    results(type).best_scores = all_best_scores;
    results(type).best_solutions = all_best_solutions;
    results(type).convergence_curves = all_convergence_curves;
    results(type).runtimes = all_runtimes;
    results(type).mean_convergence = mean_convergence;
    results(type).std_convergence = std_convergence;
    
    save(sprintf('results_problem_%d.mat', type), 'results');
end

%% 最终汇总统计
% fprintf('\n======= 所有问题最终汇总 =======\n');
% for type = 1:10
%     fprintf('\n问题 %d:\n', type);
%     for i = 1:num_algorithms
%         mean_score = mean(all_best_scores(:, i));
%         fprintf('  %s: %.6e\n', algorithms{i}, mean_score);
%     end
% end