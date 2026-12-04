function [Best_score, Best_pos, Convergence_curve] = DALA(N, Max_iter, lb, ub, dim, fobj)
% ------------------- 初始化 -------------------
if isscalar(lb), lb = lb * ones(1, dim); end
if isscalar(ub), ub = ub * ones(1, dim); end
X = initialization(N, dim, ub, lb);
Best_pos = zeros(1, dim);       
Best_score = inf;               
fitness = zeros(1, N);          
vec_flag = [1, -1];             
Convergence_curve = zeros(1, Max_iter); 
FEs = 0;                        
% 初始评估
for i = 1:N
    fitness(i) = fobj(X(i,:));        
    FEs = FEs + 1;                    
    if fitness(i) < Best_score        
        Best_score = fitness(i);
        Best_pos = X(i,:);
    end
end
% ------------------- 主循环 -------------------
for Iter = 1:Max_iter
    
    % 参数设置
    RB = randn(N, dim);                            
    F = vec_flag(randi(2));                        
    theta = 2 * atan(1 - Iter / Max_iter);         
    Xnew = zeros(N, dim);                          
    
    % ================= [准备] 排名计算 =================
    % 每一代只排一次序，后面直接复用 sorted_idx
    [~, sorted_idx] = sort(fitness); 
    Rank_Map = zeros(1, N);
    Rank_Map(sorted_idx) = 1:N;      
    % =================================================
    
    % ---------- 合并的单循环：基础生成 + 贪心择优 + JADE ----------
    for i = 1:N
        % 提前计算共用的变量
        E = 2 * log(1 / rand) * theta;             
        Pi = (Rank_Map(i) / N)^2; % 自适应选择概率 (贯穿全流程共用)
        P_trig = (2 * Rank_Map(i) / N - 1)^2; % U型触发概率
        
        % --- 第一阶段：生成 DALA 候选位置 Xnew ---
        if E > 1
            % 高能阶段 (勘探)
            if rand < Pi
                r1 = 2 * rand(1, dim) - 1;         
                Xnew(i, :) = Best_pos + F .* RB(i, :) .* ...
                    (r1 .* (Best_pos - X(i, :)) + (1 - r1) .* (X(i, :) - X(randi(N), :)));
            else
                r2 = rand() * (1 + sin(0.5 * Iter)); 
                Xnew(i, :) = X(i, :) + F * r2 * (Best_pos - X(randi(N), :));
            end
        else
            % 低能阶段 (开发)
            if rand < Pi
                radius = norm(Best_pos - X(i, :));     
                spiral = radius * (sin(2 * pi * rand()) + cos(2 * pi * rand())); 
                Xnew(i, :) = Best_pos + F * X(i, :) * spiral * rand();           
            else
                G = 2 * sign(rand - 0.5) * (1 - Iter / Max_iter);   % random-sign decay weight, must be written explicitly in the paper (Eq.(7))                
                Xnew(i, :) = Best_pos + F * G * Levy(dim) .* (Best_pos - X(i, :)); 
            end
        end
        
        % --- 第二阶段：评估与 U型触发贪心联动 ---
        Xnew(i, :) = max(min(Xnew(i, :), ub), lb); % 边界约束
        newfit = fobj(Xnew(i, :));                 % 计算适应度
        FEs = FEs + 1;
        
        % 判断是否执行额外的贪心策略
        if rand() < P_trig
            % ==================== 激活贪心机制 ====================
            % 直接复用上面算好的 Pi 决定是用 OBL 还是 邻域搜索
            if rand < Pi
                % === 策略 A: 反向学习 (针对差生) ===
                Xalt = lb + ub - X(i, :); 
                Xalt = max(min(Xalt, ub), lb); 
            else
                % === 策略 B: 拓扑邻域搜索 (针对优生) ===
                K_neighbors = max(2, round(0.1 * N)); 
                neighbor_pool = randperm(N, K_neighbors);
                neighbor_pool(neighbor_pool == i) = []; 
                if isempty(neighbor_pool), neighbor_pool = randperm(N, 1); end
                
                [~, best_idx_local] = min(fitness(neighbor_pool));
                best_neighbor_idx = neighbor_pool(best_idx_local);
                best_neighbor_pos = X(best_neighbor_idx, :);
                % Paper Sec. 3.2.2: if every neighbour is worse than the current
                % individual, keep the current position (Z_nbest,i = Z_i).
                if fitness(best_neighbor_idx) > fitness(i)
                    best_neighbor_pos = X(i, :);
                end
                
                Xalt = X(i, :) + F * rand() * (best_neighbor_pos - X(i, :));
                Xalt = max(min(Xalt, ub), lb); 
            end
            
            % 计算备用位置适应度
            fit_alt = fobj(Xalt);
            FEs = FEs + 1;
            
            % --- 三选一贪婪择优 ---
            [~, strategy_idx] = min([fitness(i), newfit, fit_alt]);
            switch strategy_idx
                case 1 % 原位置最好，不变
                case 2
                    X(i, :) = Xnew(i, :); 
                    fitness(i) = newfit;
                case 3
                    X(i, :) = Xalt; 
                    fitness(i) = fit_alt;
            end
            
        else
            % ==================== 省流模式 ====================
            % 中间排名的个体，只进行基础的 ALA 比较 (二选一)
            if newfit < fitness(i)
                X(i, :) = Xnew(i, :);
                fitness(i) = newfit;
            end
        end
        
        % 更新全局最优
        if fitness(i) < Best_score
            Best_score = fitness(i);
            Best_pos = X(i, :);
        end
        
        % --- 第三阶段：JADE 策略 ---
        if rand < 0.3
            p_percentage = 0.3;   % paper Sec. 3.3 / Table 2: p-best pool = 30% 
            top_count = max(1, round(p_percentage * N));
            
            % 复用 sorted_idx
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
    end % 结束主体的单循环
    
    Convergence_curve(Iter) = Best_score;
end
end

% ---------- 子函数区域 ----------
function o = Levy(d)
    beta = 1.5;                                         
    sigma = (gamma(1 + beta) * sin(pi * beta / 2) / ...
        (gamma((1 + beta) / 2) * beta * 2^((beta - 1) / 2)))^(1 / beta); 
    u = randn(1, d) * sigma;                            
    v = randn(1, d);                                    
    o = u ./ abs(v).^(1 / beta);                        
end
function X = initialization(N, dim, ub, lb)
    X = rand(N, dim) .* (ub - lb) + lb;                 
end