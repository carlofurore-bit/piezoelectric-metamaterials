%% Point 2: compare transverse waves in the uniform OFF and ON scans
% Run beside the course readuff function. Wavenumbers are in rad/m.
% Original report grid. run_project_point2_fit compares this with 0.25 rad/m.
model = readtable('point2_model_wavenumbers.csv');
scanFolder = fullfile('..','Project-20261123','Data Nonreciprocal','Data Nonreciprocal');
off = measuredBranch(fullfile(scanFolder,'Scan_time_off.unv'),model.Hz,2);
on = measuredBranch(fullfile(scanFolder,'Scan_time_on.unv'),model.Hz,2);

% Refine peak locations without adding temporal FFT bins.
fineOff = measuredBranch(fullfile(scanFolder,'Scan_time_off.unv'),model.Hz,0.25);
fineOn = measuredBranch(fullfile(scanFolder,'Scan_time_on.unv'),model.Hz,0.25);

%% Experimental change at the same frequency
deltaK = on.k-off.k;
wavelengthOC = 2*pi./off.k;
wavelengthNC = 2*pi./on.k;
speedOC = model.Hz.*wavelengthOC;
speedNC = model.Hz.*wavelengthNC;
summary = table(model.Hz,off.k,on.k,deltaK,1000*wavelengthOC,1000*wavelengthNC,speedOC,speedNC, ...
    'VariableNames',{'Hz','OC_rad_m','NC_rad_m','Change_rad_m','OC_mm','NC_mm','OC_m_s','NC_m_s'});
disp(summary(1:15:end,:))
disp(table(median(deltaK),min(deltaK),max(deltaK),off.resolution,on.resolution, ...
    'VariableNames',{'MedianChange','MinChange','MaxChange','OC_resolution','NC_resolution'}))

%% Compare the predicted shift at 6.7 nF patch capacitance
predictedChange = [model.TM_NC67-model.TM_OC model.FEM_NC67-model.FEM_OC];
comparison = table(["Transfer matrix";"COMSOL"], ...
    median(predictedChange,1)',median(abs(predictedChange-deltaK),1)', ...
    'VariableNames',{'Model','MedianPredictedChange','MedianAbsoluteChangeError'});
disp(comparison)

%% Coupling from the course model and matched COMSOL modes
k31 = 0.351;
freeCap = 6.7e-9;
clampedCap = freeCap*(1-k31^2);
negativeMagnitude = 4.4e-9*13.7/7.5;
seriesCoupling = k31*sqrt(negativeMagnitude/(negativeMagnitude-clampedCap));
disp(table(k31,seriesCoupling))
% First two transverse modes at the same zone boundary, ka = pi.
modes = readtable('point2_zone_boundary_modes.csv');
modes.ModalCouplingSquared = 1-(modes.SC_Hz./modes.OC_Hz).^2;
modes.ModalCoupling = sqrt(modes.ModalCouplingSquared);
disp(modes)

%% Compare extraction steps and run the bounded fit
disp(table(model.Hz(1:15:end),fineOff.k(1:15:end),fineOn.k(1:15:end), ...
    'VariableNames',{'Hz','RefinedOC','RefinedNC'}))

%% Measured and predicted dispersion
figure
f = model.Hz/1000;
plot(f,fineOff.k,'o','Color',[0 0.32 0.58],'MarkerSize',4)
hold on
plot(f,fineOn.k,'s','Color',[0.75 0.27 0.05],'MarkerSize',4)
plot(f,model.TM_OC,'-','Color',[0 0.32 0.58])
plot(f,model.TM_NC67,'-','Color',[0.75 0.27 0.05])
plot(f,model.FEM_OC,'--','Color',[0 0.32 0.58])
plot(f,model.FEM_NC67,'--','Color',[0.75 0.27 0.05])
xlabel('Frequency (kHz)')
ylabel('|k| (rad/m)')
legend('OFF measured','ON measured','OFF transfer matrix','ON transfer matrix', ...
    'OFF COMSOL','ON COMSOL','Location','northwest')
grid on

%% Bounded calibration study
run_project_point2_fit
