function [Best_score, Best_pos, Convergence_curve] = EALA(N, Max_iter, lb, ub, dim, fobj)
% EALA - Enhanced Artificial Lemming Algorithm
% Reference: Zhu X., Jia C., Zhao J., et al. "An Enhanced Artificial Lemming
% Algorithm and Its Application in UAV Path Planning", Biomimetics 2025, 10(6):377.
%
% Differences with respect to the original ALA (see ALA.m):
%   1) Kent chaotic map based population initialization          (Eq. 11-12, r = 0.4)
%   2) Adaptive randomized energy perturbation                   (Eq. 13, gamma = 0.1)
%          theta_new = theta * (1 + gamma * N(0,1))
%   3) DE-inspired hybrid mutation applied to every trial vector (Eq. 14)
%          Xnew = Xnew + D*(Best_pos - Xnew) + D*(X_r1 - X_r2),  D ~ U(0,1)
%
% Inputs / outputs follow the convention used by the DALA code library:
%   N, Max_iter, lb, ub, dim, fobj  -> Best_score, Best_pos, Convergence_curve
% Only ASCII characters are used in this file on purpose.

% ---------- bounds ----------
if isscalar(lb), lb = lb * ones(1, dim); end
if isscalar(ub), ub = ub * ones(1, dim); end

% ---------- 1) Kent chaotic initialization (Eq. 11-12) ----------
r = 0.4;                                  % empirically optimal Kent parameter
chaos = zeros(1, N * dim);
chaos(1) = rand();
for k = 2:(N * dim)
    if chaos(k - 1) <= r
        chaos(k) = chaos(k - 1) / r;
    else
        chaos(k) = (1 - chaos(k - 1)) / (1 - r);
    end
end
chaos = reshape(chaos, N, dim);           % row i = chaotic sequence of individual i
X = lb + chaos .* (ub - lb);              % scale each dimension to [lb_j, ub_j]
X = max(min(X, ub), lb);

% ---------- initialization ----------
Best_pos = zeros(1, dim);
Best_score = inf;
fitness = zeros(1, N);
vec_flag = [1, -1];                       % direction flag F in {-1, +1}
Convergence_curve = zeros(1, Max_iter);
FEs = 0;

for i = 1:N
    fitness(i) = fobj(X(i, :));
    FEs = FEs + 1;
    if fitness(i) < Best_score
        Best_score = fitness(i);
        Best_pos = X(i, :);
    end
end

% ---------- main loop ----------
for Iter = 1:Max_iter

    RB = randn(N, dim);                                  % Brownian motion steps
    F = vec_flag(randi(2));                              % random direction
    theta = 2 * atan(1 - Iter / Max_iter);               % Eq. (10)
    theta_new = theta * (1 + 0.1 * randn());             % 2) Eq. (13), gamma = 0.1
    Xnew = zeros(N, dim);

    for i = 1:N
        E = 2 * log(1 / rand) * theta_new;               % perturbed energy factor

        if E > 1
            % ----- exploration stage -----
            if rand < 0.3
                r1 = 2 * rand(1, dim) - 1;
                Xnew(i, :) = Best_pos + F .* RB(i, :) .* ...
                    (r1 .* (Best_pos - X(i, :)) + (1 - r1) .* (X(i, :) - X(randi(N), :)));   % Eq. (2)
            else
                r2 = rand() * (1 + sin(0.5 * Iter));
                Xnew(i, :) = X(i, :) + F * r2 * (Best_pos - X(randi(N), :));                % Eq. (4)-(5)
            end
        else
            % ----- exploitation stage -----
            if rand < 0.5
                radius = norm(Best_pos - X(i, :));
                spiral = radius * (sin(2 * pi * rand()) + cos(2 * pi * rand()));
                Xnew(i, :) = Best_pos + F * X(i, :) * spiral * rand();                      % Eq. (6)-(7)
            else
                G = 2 * sign(rand - 0.5) * (1 - Iter / Max_iter);
                Xnew(i, :) = Best_pos + F * G * Levy(dim) .* (Best_pos - X(i, :));          % Eq. (8)-(9)
            end
        end

        % ----- 3) DE-inspired hybrid mutation (Eq. 14) -----
        % D ~ U(0,1); r1_idx, r2_idx are two distinct random individuals
        D = rand();
        idx = randperm(N, 3);
        r1_idx = idx(1);
        r2_idx = idx(2);
        if r1_idx == i || r2_idx == i
            % keep r1_idx / r2_idx away from individual i when possible
            pool = setdiff(1:N, i);
            pick = pool(randperm(numel(pool), 2));
            r1_idx = pick(1);
            r2_idx = pick(2);
        end
        Xnew(i, :) = Xnew(i, :) + D * (Best_pos - Xnew(i, :)) + ...
            D * (X(r1_idx, :) - X(r2_idx, :));
    end

    % ---------- boundary handling, evaluation and greedy selection ----------
    for i = 1:N
        Xnew(i, :) = max(min(Xnew(i, :), ub), lb);
        newfit = fobj(Xnew(i, :));
        FEs = FEs + 1;

        if newfit < fitness(i)                % greedy update of the individual
            X(i, :) = Xnew(i, :);
            fitness(i) = newfit;
        end

        if newfit < Best_score                % update of the global best
            Best_pos = X(i, :);
            Best_score = newfit;
        end
    end

    Convergence_curve(Iter) = Best_score;
end
end

% ---------- Levy flight ----------
function o = Levy(d)
beta = 1.5;
sigma = (gamma(1 + beta) * sin(pi * beta / 2) / ...
    (gamma((1 + beta) / 2) * beta * 2^((beta - 1) / 2)))^(1 / beta);
u = randn(1, d) * sigma;
v = randn(1, d);
o = u ./ abs(v).^(1 / beta);
end
