% Independent check of the paper's exact results in MATLAB.
% Uses the Symbolic Math Toolbox, so the formulas are checked for every rate, not one value.
% Run with:  matlab -batch "run('matlab/check_paper.m')"

syms a n x
P = (1 - 4*a)*eye(4) + a*ones(4);
lambda = 1 - 4*a;
closedForm = @(k) lambda^k*eye(4) + (1 - lambda^k)/4*ones(4);

% The n-step formula, by induction: it holds at n = 0, and one more step of P advances it.
assert(isequal(simplify(closedForm(sym(0))), sym(eye(4))))
assert(all(isAlways(simplify(expand(closedForm(n)*P - closedForm(n + 1))) == 0), 'all'))

% Eigenvalues: 1 once and 1 - 4a three times.
assert(isAlways(simplify(charpoly(P, x) - (x - 1)*(x - lambda)^3) == 0))

% Convergence times, found by multiplying out powers of P one generation at a time
% until every entry is within the tolerance of 1/4. Columns: a, tolerance, exact, bound.
cases = [1/100 1/100 106 113; 1/1000 1/100 1078 1149; 1/20 1/100 20 21; 1/10 1/100 9 10];
for row = cases.'
    Q = eye(4); step = double(subs(P, a, row(1))); k = 0;
    while max(abs(Q - 1/4), [], 'all') >= row(2)
        Q = Q*step; k = k + 1;
    end
    bound = ceil(log(row(2))/log(1 - 4*row(1)));
    fprintf('a = %-6g  exact %5d  bound %5d\n', row(1), k, bound)
    assert(k == row(3) && bound == row(4))
end
disp('All checks pass.')
