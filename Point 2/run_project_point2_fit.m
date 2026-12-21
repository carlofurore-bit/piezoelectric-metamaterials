%% Fit the free patch capacitance to the uniform ON scan
% Use all 61 measured frequencies. Keep the external shunt fixed.
addpath(fullfile('..','Point 1'))
reference = readtable('point2_model_wavenumbers.csv');
folder = fullfile('..','Project-20261123','Data Nonreciprocal','Data Nonreciprocal');
frequency = reference.Hz;
on = measuredBranch(fullfile(folder,'Scan_time_on.unv'),frequency,0.25);
off = measuredBranch(fullfile(folder,'Scan_time_off.unv'),frequency,0.25);
coarse = measuredBranch(fullfile(folder,'Scan_time_on.unv'),frequency,2);
Ct = (6.7:0.001:7);
Cn = 4.4*13.7/7.5;
E = 62e9*(Cn-Ct)./(Cn-Ct*(1-0.351^2));
D0 = 70e9*0.020*0.001^3/12;
Ip = 0.020*0.001^3/12 + 0.020*0.001*0.001^2;
D = D0+2*E*Ip;
tm = zeros(numel(frequency),numel(Ct));
for j = 1:numel(frequency)
    omega = 2*pi*frequency(j);
    bare = Tmatrix_with_piezo(omega,0.054,D0,0.002);
    for c = 1:numel(Ct)
        patch = Tmatrix_with_piezo(omega,0.370,D(c),0.022);
        lambda = eig(patch*bare);
        [decay,index] = min(abs(log(abs(lambda))));
        assert(decay<1e-6)
        tm(j,c) = (2*pi-abs(angle(lambda(index))))/0.024;
    end
end

%% COMSOL values are independent solves at 0.05 nF intervals
modes = readmatrix('point2_comsol_sweep.csv');
cap = unique(modes(:,1))';
fem = zeros(numel(frequency),numel(cap));
for c = 1:numel(cap)
    selected = modes(:,1)==cap(c);
    fem(:,c) = (2-interp1(modes(selected,3),modes(selected,2),frequency))*pi/0.024;
end
assert(max(abs(fem(:,1)-reference.FEM_NC67))<0.05)
tmError = sqrt(mean((tm-on.k).^2));
femError = sqrt(mean((fem-on.k).^2));
[~,i] = min(tmError);
[~,j] = min(femError);
shift = on.k-off.k;
tmShift = sqrt(mean((tm-reference.TM_OC-shift).^2));
femShift = sqrt(mean((fem-reference.FEM_OC-shift).^2));
[~,u] = min(tmShift);
[~,v] = min(femShift);
disp(table(["TM";"COMSOL"],[Ct(i);cap(j)],[tmError(i);femError(j)], ...
    [Ct(u);cap(v)],[tmShift(u);femShift(v)], ...
    'VariableNames',{'Model','FitON_nF','RMSE_ON','FitShift_nF','RMSE_shift'}))
disp(table(cap',tmError(1:50:end)',femError',tmShift(1:50:end)',femShift', ...
    'VariableNames',{'nF','TM_ON','FEM_ON','TM_shift','FEM_shift'}))
figure
tiledlayout(2,1)
nexttile
plot(Ct,tmError,cap,femError,'o-')
ylabel('ON RMSE (rad/m)')
xlabel('Free patch capacitance (nF)')
legend('Transfer matrix','COMSOL')
grid on
nexttile
plot(frequency/1000,coarse.k,'o',frequency/1000,on.k,'.')
ylabel('Measured ON |k| (rad/m)')
xlabel('Frequency (kHz)')
legend('2 rad/m grid','0.25 rad/m grid','Location','northwest')
grid on
