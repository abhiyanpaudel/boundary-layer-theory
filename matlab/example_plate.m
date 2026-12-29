clear
clc
close all

U = 5;
L = 0.1;
nu = 1.47e-5;
rho = 1.225;
sol = blasius();
x = linspace(0.001,L,200);
p = flat_plate(x,U,nu,rho,sol);
fprintf('Wall curvature = %.9f\n',sol.h(1))
fprintf('Cd = %.7f\n',p.cd(end))

subplot(1,2,1)
hold on
for xi = [L/4 L/2 L]
    y = sol.eta*sqrt(nu*xi/U);
    plot(sol.g,1000*y,'DisplayName',sprintf('x = %g mm',1000*xi))
end
xlabel('u/U')
ylabel('y (mm)')
ylim([0 4])
legend('show','Location','northwest')

subplot(1,2,2)
plot(1000*x,1000*[p.delta99; p.delta_star; p.theta; p.delta3].')
xlabel('x (mm)')
ylabel('Thickness (mm)')
legend('\delta_{99}','\delta^*','\theta','\delta_3','Location','northwest')
