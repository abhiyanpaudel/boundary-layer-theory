function p = flat_plate(x,U,nu,rho,sol)
% SI units. cd is based on the area of one face from 0 to x.
if nargin < 2, U = 5; end
if nargin < 3, nu = 1.47e-5; end
if nargin < 4, rho = 1.225; end
if nargin < 5, sol = blasius(); end
validateattributes(x,{'numeric'},{'nonempty','real','positive','finite'})
for a = {U,nu,rho}
    validateattributes(a{1},{'numeric'},{'real','scalar','positive','finite'})
end

eta = sol.eta;
g = sol.g;
Re = U*x/nu;
scale = x./sqrt(Re);
j = find(g >= 0.99,1);
eta99 = interp1(g(j-1:j),eta(j-1:j),0.99);
delta99 = scale*eta99;
delta_star = scale*trapz(eta,1-g);
theta = scale*trapz(eta,g.*(1-g));
delta3 = scale*trapz(eta,g.*(1-g.^2));

% Schlichting and Gersten, 9th ed., Section 6.5
cf = 2*sol.h(1)./sqrt(Re);
tau = 0.5*rho*U^2*cf;
cd = 2*cf;
drag = rho*U^2*theta;
loss = 0.5*rho*U^3*delta3;
p = struct('Re',Re,'delta99',delta99,'delta_star',delta_star,...
    'theta',theta,'cf',cf,'tau',tau,'cd',cd,...
    'delta3',delta3,'drag',drag,'loss',loss);
end
