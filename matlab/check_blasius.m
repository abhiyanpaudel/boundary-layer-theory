sol = blasius();
assert(sol.f(1) == 0 && sol.g(1) == 0)
assert(abs(sol.g(end)-1) < 1e-11)
assert(abs(sol.h(1)-0.3320573362) < 2e-9)
assert(all(diff(sol.g) >= -1e-13))

% Kundu et al., Table 10.1
u = [0.3297 0.6297 0.8459 0.9555 0.9915];
assert(max(abs(sol.g(101:100:501)-u)) < 2e-4)

p = flat_plate([0.025 0.1],5,1.47e-5,1.225,sol);
assert(abs(p.delta99(2)/p.delta99(1)-2) < 1e-12)
assert(abs(p.tau(2)/p.tau(1)-0.5) < 1e-12)
assert(abs(p.delta_star(1)/p.theta(1)-2.5911) < 5e-5)
assert(abs(p.cf(2)*sqrt(p.Re(2))-0.664115) < 1e-6)
assert(max(abs(p.cd-2*p.cf)) < 1e-12)
assert(abs(p.cd(2)*0.1/2-p.theta(2)) < 2e-9)

q = flat_plate([0.025 0.1],10,1.47e-5,1.225,sol);
scale = [0.025 0.1]./sqrt(p.Re);
diss = 4*trapz(sol.eta,sol.h.^2);
assert(max(abs(p.delta3./scale-1.0444)) < 3e-5)
assert(max(abs(p.delta3./scale-diss)) < 3e-6)
assert(max(abs(p.loss-0.5*1.225*5^3*scale*diss)) < 2e-7)
assert(max(abs(q.drag./p.drag-2^1.5)) < 1e-10)
assert(max(abs(q.loss./p.loss-2^2.5)) < 1e-10)

a = blasius('euler',100);
b = blasius('euler',200);
assert(abs(b.h(1)-sol.h(1)) < abs(a.h(1)-sol.h(1)))
disp('Blasius checks passed.')
