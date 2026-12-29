function sol = blasius(method,n,eta_max)
% Kundu et al., 6th ed., Eqs. (10.27)-(10.29)
if nargin < 1, method = 'rk4'; end
if nargin < 2, n = 1000; end
if nargin < 3, eta_max = 10; end
if ~strcmp(method,'euler') && ~strcmp(method,'rk4')
    error('Use euler or rk4.')
end
validateattributes(eta_max,{'numeric'},{'scalar','real','>=',6,'<=',20})
validateattributes(n,{'numeric'},{'scalar','real','finite','integer','>=',10*eta_max})

eta = linspace(0,eta_max,n+1);
s = 0.2;
shots = zeros(20,2);
for k = 1:20
    [f,g,h] = march(eta,s,method);
    err = g(end) - 1;
    shots(k,:) = [s err];
    if abs(err) < 1e-11
        sol = struct('eta',eta,'f',f,'g',g,'h',h,'shots',shots(1:k,:));
        return
    end
    if k == 1
        s = 0.5;
    else
        s0 = shots(k-1,1);
        err0 = shots(k-1,2);
        s = s - err*(s-s0)/(err-err0);
    end
end
error('Shooting did not converge.')
end

function [f,g,h] = march(eta,s,method)
dt = eta(2) - eta(1);
y = zeros(3,length(eta));
y(3,1) = s;
for i = 2:length(eta)
    q = y(:,i-1);
    k1 = rhs(q);
    if strcmp(method,'euler')
        y(:,i) = q + dt*k1;
    else
        k2 = rhs(q + 0.5*dt*k1);
        k3 = rhs(q + 0.5*dt*k2);
        k4 = rhs(q + dt*k3);
        y(:,i) = q + dt*(k1 + 2*k2 + 2*k3 + k4)/6;
    end
end
f = y(1,:);
g = y(2,:);
h = y(3,:);
end

function dq = rhs(q)
f = q(1);
g = q(2);
h = q(3);
dq = [g; h; -0.5*f*h];
end
