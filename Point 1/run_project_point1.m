%% Point 1. Flexural waves in one time-invariant patch pitch
% Dimensions and patch properties: Marconi et al., pp. 1-2 and Table I.
% Aluminium properties: course Exercise 3 substrate (nominal values).
width = 20e-3;
coreHeight = 1e-3;
patchHeight = 1e-3;
patchLength = 22e-3;
bareLength = 2e-3;
pitch = bareLength + patchLength;
coreModulus = 70e9;
coreDensity = 2700;
patchDensity = 7900;
shortModulus = 62e9;
k31 = 0.351;

%% SC and OC depend on k31 alone. Fit the powered shunt in Point 2.
openModulus = shortModulus/(1-k31^2);
patchModulus = [shortModulus openModulus];
states = ["SC" "OC"];

%% Section properties for transverse bending about the width axis
coreArea = width*coreHeight;
patchArea = width*patchHeight;
coreInertia = width*coreHeight^3/12;
offset = (coreHeight+patchHeight)/2;
patchInertia = width*patchHeight^3/12 + patchArea*offset^2;
sandwichInertia = coreInertia + 2*patchInertia;
bareRigidity = coreModulus*coreInertia;
patchedRigidity = bareRigidity + 2*patchModulus*patchInertia;
sandwichModulus = patchedRigidity/sandwichInertia;
bareMass = coreDensity*coreArea;
patchedMass = bareMass + 2*patchDensity*patchArea;
sectionResults = table(states',patchModulus'/1e9,sandwichModulus'/1e9,patchedRigidity', ...
    'VariableNames',{'State','Patch_GPa','Sandwich_GPa','EI_Nm2'});
disp(sectionResults)

%% Bloch analysis of the lossless cell using the Exercise 3 transfer matrices
% Positive frequencies avoid the removable singularity at zero in the TM.
frequency = (10:10:40000)';
phase = zeros(length(frequency),length(states));
attenuation = zeros(size(phase));
for state = 1:length(states)
    for sample = 1:length(frequency)
        omega = 2*pi*frequency(sample);
        bare = Tmatrix_with_piezo(omega,bareMass,bareRigidity,bareLength);
        patched = Tmatrix_with_piezo(omega,patchedMass,patchedRigidity(state),patchLength);
        multipliers = eig(patched*bare);
        % Least spatial decay selects the propagating pair in a pass band.
        [attenuation(sample,state),mode] = min(abs(log(abs(multipliers))));
        phase(sample,state) = abs(angle(multipliers(mode)))/pi;
    end
end

%% Sampled stop bands (edge uncertainty up to one frequency step)
for state = 1:length(states)
    inGap = attenuation(:,state) > 1e-6;
    starts = find(diff([false; inGap]) == 1);
    ends = find(diff([inGap; false]) == -1);
    disp(states(state))
    disp(table(frequency(starts),frequency(ends),'VariableNames',{'FirstStopSample_Hz','LastStopSample_Hz'}))
end

%% Figures
figure
bar(categorical(states,states),[patchModulus; sandwichModulus]'/1e9)
ylabel('Young''s modulus (GPa)')
legend('Patch','Patched section')
grid on

figure
tiledlayout(2,1)
nexttile
plot(phase,frequency/1000)
xlabel('|Re(ka)| / pi')
ylabel('Frequency (kHz)')
legend(states)
grid on
nexttile
plot(frequency/1000,attenuation)
xlabel('Frequency (kHz)')
ylabel('Least attenuation (Np/cell)')
grid on
