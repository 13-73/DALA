function [Best_score, Best_pos, Convergence_curve] = MsIALA(N, Max_iter, lb, ub, dim, fobj)
% MsIALA - Multi-strategy Improved Artificial Lemming Algorithm
% Reference: Xie Y., Sun Z., Yuan K., Sun Z. "3D UAV Route Optimization in Complex
% Environments Using an Enhanced Artificial Lemming Algorithm", Symmetry 2025, 17(6):946.
%
% Three strategies on top of the original ALA (ALA.m):
%   1) Cubic chaotic map initialization                     (Eq. 29, rho = 2.595)
%          x_{n+1} = rho * x_n * (1 - x_n^2),  x in (0,1)
%   2) Double adaptive t-distribution perturbation         (Eq. 30-32)
%          n(t)   = exp(4 * (t/Tmax)^2)                    (Eq. 31, adaptive d.o.f.)
%          Znew   = Zcand                                   if rand > 1 - sqrt(t/Tmax)
%                   Zcand + t(n) .* Zcand                   otherwise
%          (a t-distributed random vector t(n) is used; see local function t_sample)
%   3) Population dynamic optimization of the worst 20%    (Eq. 33)
%          Znew_poor = Z_poor + rand * (Z_best - Z_poor)
%
% NOTE on Eq. (32): the paper's pseudocode writes the condition as
% "rand > 1 - sqrt(t/Tmax)", while the accompanying text states that a LARGE
% proportion of individuals is perturbed in the EARLY stage and a small proportion
% in the LATE stage. The two statements are complementary; the implementation below
% follows the text (perturbation probability = 1 - sqrt(t/Tmax), decreasing with t).
% If the pseudocode reading is preferred, replace the condition marked [FLAG].
%
% Inputs / outputs follow the convention used by the DALA code library.
% Only ASCII characters are used in this file on purpose.

if isscalar(lb), lb = lb * ones(1, dim); end
if isscalar(ub), ub = ub * ones(1, dim); end

% ---------- 1) Cubic chaotic map initialization (Eq. 29) ----------
rho = 2.595;
chaos = zeros(1, N * dim);
chaos(1) = 0.05 + 0.9 * rand();            % x0 in (0,1), away from 0/1
for k = 2:(N * dim)
    chaos(k) = rho * chaos(k - 1) * (1 - chaos(k - 1)^2);
end
chaos = reshape(chaos, N, dim);
X = lb + chaos .* (ub - lb);
X = max(min(X, ub), lb);

% ---------- initialization ----------
Best_pos = zeros(1, dim);
Best_score = inf;
fitness = zeros(1, N);
vec_flag = [1, -1];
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

nPoor = max(1, round(0.2 * N));            % size of the inferior population (20%)

% ---------- main loop ----------
for Iter = 1:Max_iter

    RB = randn(N, dim);
    F = vec_flag(randi(2));
    theta = 2 * atan(1 - Iter / Max_iter);                 % Eq. (28)
    degFree = exp(4 * (Iter / Max_iter)^2);                % 2) Eq. (31)
    % [FLAG] perturbation probability: 1 - sqrt(t/Tmax), large in the early stage
    pPerturb = 1 - sqrt(Iter / Max_iter);
    Xnew = zeros(N, dim);

    for i = 1:N
        E = 2 * log(1 / rand) * theta;

        if E > 1
            % ----- exploration -----
            if rand < 0.3
                r1 = 2 * rand(1, dim) - 1;
                Xnew(i, :) = Best_pos + F .* RB(i, :) .* ...
                    (r1 .* (Best_pos - X(i, :)) + (1 - r1) .* (X(i, :) - X(randi(N), :)));   % Eq. (18)
            else
                r2 = rand() * (1 + sin(0.5 * Iter));
                Xnew(i, :) = X(i, :) + F * r2 * (Best_pos - X(randi(N), :));                % Eq. (21)
            end
        else
            % ----- exploitation -----
            if rand < 0.5
                radius = norm(Best_pos - X(i, :));
                spiral = radius * (sin(2 * pi * rand()) + cos(2 * pi * rand()));
                Xnew(i, :) = Best_pos + F * X(i, :) * spiral * rand();                      % Eq. (23)
            else
                G = 2 * sign(rand - 0.5) * (1 - Iter / Max_iter);
                Xnew(i, :) = Best_pos + F * G * Levy(dim) .* (Best_pos - X(i, :));          % Eq. (26)
            end
        end

        % ----- 2) double adaptive t-distribution perturbation (Eq. 32) -----
        if rand < pPerturb
            Xnew(i, :) = Xnew(i, :) + t_sample(degFree, dim) .* Xnew(i, :);
        end
    end

    % ---------- boundary handling, evaluation and greedy selection ----------
    for i = 1:N
        Xnew(i, :) = max(min(Xnew(i, :), ub), lb);
        newfit = fobj(Xnew(i, :));
        FEs = FEs + 1;
        if newfit < fitness(i)
            X(i, :) = Xnew(i, :);
            fitness(i) = newfit;
            if newfit < Best_score
                Best_pos = X(i, :);
                Best_score = newfit;
            end
        end
    end

    % ---------- 3) population dynamic optimization (Eq. 33) ----------
    [~, order] = sort(fitness, 'ascend');
    poor = order(end - nPoor + 1:end);                     % the worst 20%
    for k = 1:nPoor
        idx = poor(k);
        Zp = X(idx, :) + rand(1, dim) .* (Best_pos - X(idx, :));
        Zp = max(min(Zp, ub), lb);
        fp = fobj(Zp);
        FEs = FEs + 1;
        if fp < fitness(idx)
            X(idx, :) = Zp;
            fitness(idx) = fp;
            if fp < Best_score
                Best_pos = Zp;
                Best_score = fp;
            end
        end
    end

    Convergence_curve(Iter) = Best_score;
end
end

% ---------- Student t random sample with (possibly non-integer) d.o.f. ----------
function t = t_sample(nu, dim)
% Student's t(nu) sample: t = z / sqrt(chi2(nu)/nu).
% The chi-square variable is drawn with the Wilson-Hilferty normal approximation,
% so that this file does not depend on the Statistics Toolbox.
z = randn(1, dim);
if exist('chi2rnd', 'file') == 2
    chi2 = chi2rnd(nu, 1, dim);
else
    a = 2 / (9 * nu);
    chi2 = nu * max(1 - a + sqrt(a) * randn(1, dim), 1e-12).^3;
end
t = z ./ sqrt(chi2 / nu);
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
