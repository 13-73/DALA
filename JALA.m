function [Best_score, Best_pos, Convergence_curve] = JALA(N, Max_iter, lb, ub, dim, fobj)
% 人工旅鼠算法（Artificial Lemming Algorithm, ALA）主函数
% 输入：
%   N         - 种群规模
%   Max_iter  - 最大迭代次数
%   lb, ub    - 每个维度的变量下界和上界（可为标量或向量）
%   dim       - 问题维度a
%   fobj      - 待优化目标函数句柄
% 输出：
%   Best_score         - 全局最优适应度
%   Best_pos           - 对应的全局最优位置（最优解）
%   Convergence_curve  - 收敛曲线，记录每一代的最优值

% 如果 lb 或 ub 是标量，扩展为 dim 维向量
if isscalar(lb), lb = lb * ones(1, dim); end
if isscalar(ub), ub = ub * ones(1, dim); end

% 初始化种群位置
X = initialization(N, dim, ub, lb);

% 初始化最优解和适应度
Best_pos = zeros(1, dim);       % 最优解位置
Best_score = inf;               % 初始最优值设为正无穷
fitness = zeros(1, N);          % 所有个体的适应度值
vec_flag = [1, -1];             % 用于方向控制（随机正向或反向）
Convergence_curve = zeros(1, Max_iter); % 收敛曲线
FEs = 0;                        % 记录函数调用次数（Function Evaluations）

% ---------- 初始种群适应度计算及最优个体更新 ----------
for i = 1:N
    fitness(i) = fobj(X(i,:));        % 评估第 i 个个体适应度
    FEs = FEs + 1;                    % 计数器加一
    if fitness(i) < Best_score        % 更新全局最优
        Best_score = fitness(i);
        Best_pos = X(i,:);
    end
end

% ---------- 主循环开始 ----------
for Iter = 1:Max_iter
    
    w_max = 1.0;
    w_min = 0.2;
    p = 2;
    w = w_max - (w_max - w_min) * (Iter / Max_iter)^p;
    
    RB = randn(N, dim);                            
    vec_flag = [1, -1];                            % 显式定义方向向量防止报错
    F = vec_flag(randi(2));                        
    theta = 2 * atan(1 - Iter / Max_iter);         
    Xnew = zeros(N, dim);                          
    
    for i = 1:N
        E = 2 * log(1 / rand) * theta;             
        
        if E > 1
            if rand < 0.3
                r1 = 2 * rand(1, dim) - 1;         
                Xnew(i, :) = Best_pos + F .* RB(i, :) .* ...
                    (r1 .* (Best_pos - X(i, :)) + (1 - r1) .* (X(i, :) - X(randi(N), :)));
            else
                r2 = rand() * (1 + sin(0.5 * Iter)); 
                Xnew(i, :) = X(i, :) + F * r2 * (Best_pos - X(randi(N), :));
            end
        else
            if rand < 0.5
                radius = norm(Best_pos - X(i, :));     
                spiral = radius * (sin(2 * pi * rand()) + cos(2 * pi * rand())); 
                Xnew(i, :) = Best_pos + F * X(i, :) * spiral * rand();           
            else
                G = 2 * sign(rand - 0.5) * (1 - Iter / Max_iter);                
                Xnew(i, :) = Best_pos + F * G * Levy(dim) .* (Best_pos - X(i, :)); 
            end
        end
    end

    % ---------- 适应度评估与种群更新 ----------
    % 修正点 1：在进入第二阶段前需先获取当前种群的排序索引，供 JADE 使用
    [~, sorted_idx] = sort(fitness); 

    for i = 1:N
        Xnew(i, :) = max(min(Xnew(i, :), ub), lb);   
        newfit = fobj(Xnew(i,:));                   
        FEs = FEs + 1;
        
        if newfit < fitness(i)                      
            X(i,:) = Xnew(i,:);
            fitness(i) = newfit;
            % 修正点 2：此处必须同步更新全局最优，否则 Best_pos 会停留在旧值
            if newfit < Best_score
                Best_score = newfit;
                Best_pos = X(i,:);
            end
        end

        % --- 第三阶段：JADE 策略 ---
        if rand < 0.3
            p_percentage = 0.3; 
            top_count = max(1, round(p_percentage * N));
            
            % 此时 sorted_idx 已在上方定义，不会报错
            pbest_pool = sorted_idx(1:top_count);
            pbest_idx = pbest_pool(randi(top_count));
            X_pbest = X(pbest_idx, :);
            
            candidates = [1:i-1, i+1:N]; 
            if length(candidates) >= 2
                rand_indices = candidates(randperm(length(candidates), 2));
                r1 = rand_indices(1); r2 = rand_indices(2);
                
                F_de = 0.5 + 0.3 * randn(); 
                F_de = max(0.1, min(1.0, F_de));
                
                Mutant = X(i,:) + F_de * (X_pbest - X(i,:)) + F_de * (X(r1,:) - X(r2,:));
                Mutant = max(min(Mutant, ub), lb);
                
                CR = 0.9; Trial = X(i,:); jrand = randi(dim);
                mask = rand(1, dim) < CR; mask(jrand) = true; Trial(mask) = Mutant(mask);
                
                fit_trial = fobj(Trial); FEs = FEs + 1;
                
                if fit_trial < fitness(i)
                    X(i,:) = Trial; 
                    fitness(i) = fit_trial;
                    if fit_trial < Best_score
                        Best_score = fit_trial; 
                        Best_pos = Trial; 
                    end
                end
            end  
        end
    end
    Convergence_curve(Iter) = Best_score;           
end
end

% ---------- Levy飞行子函数 ----------
function o = Levy(d)
beta = 1.5;                                         % Levy指数
sigma = (gamma(1 + beta) * sin(pi * beta / 2) / ...
    (gamma((1 + beta) / 2) * beta * 2^((beta - 1) / 2)))^(1 / beta); % Levy分布标准差
u = randn(1, d) * sigma;                            % 正态变量 u
v = randn(1, d);                                    % 正态变量 v
o = u ./ abs(v).^(1 / beta);                        % 输出符合 Levy 分布的跳跃步长
end

% ---------- 均匀随机初始化函数 ----------
function X = initialization(N, dim, ub, lb)
X = rand(N, dim) .* (ub - lb) + lb;                 % 在每一维范围内均匀采样初始化种群
end
