function T = Tmatrix_with_piezo(w,rho_A,EJ,L)

% Sub-function tu calculate the T matrix
% for an uniform beam element
% given the frequency and
% the beam section parameters

% Analytical computation

k = sqrt(w*sqrt(rho_A/EJ));
mu = k*L;
T11 = (cos(mu)+cosh(mu))/2;
T12 = (sin(mu)+sinh(mu))/2/k;
T13 = (cos(mu)-cosh(mu))/(2*k^2*EJ);
T14 = (sin(mu)-sinh(mu))/(2*k^3*EJ);
T21 = k/2*(-sin(mu)+sinh(mu));
T22 = (cos(mu)+cosh(mu))/2;
T23 = -(sin(mu)+sinh(mu))/(2*k*EJ);
T24 = (cos(mu)-cosh(mu))/(2*k^2*EJ);
T31 = k^2*EJ/2*(cos(mu)-cosh(mu));
T32 = k*EJ/2*(sin(mu)-sinh(mu));
T33 = (cos(mu)+cosh(mu))/2;
T34 = (sin(mu)+sinh(mu))/2/k;
T41 = -k^3*EJ*(sin(mu)+sinh(mu))/2;
T42 = k^2*EJ*(cos(mu)-cosh(mu))/2;
T43 = k*(-sin(mu)+sinh(mu))/2;
T44 = (cos(mu)+cosh(mu))/2;

T =  [T11 T12 T13 T14;
      T21 T22 T23 T24;
      T31 T32 T33 T34;
      T41 T42 T43 T44];
