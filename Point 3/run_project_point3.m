%% Basic point 3: series L, RL, RC(-C) and RLC(-C) shunts
% Project specimen: Marconi et al., p.1 and Table I. Each patch has a shunt.
addpath(fullfile('Point 1'))
width = 20e-3;
coreHeight = 1e-3;
patchHeight = 1e-3;
bareLength = 2e-3;
patchLength = 22e-3;
coreE = 70e9;
shortE = 62e9;
k31 = 0.351;
openE = shortE/(1-k31^2);
freeCap = 6.7e-9;
clampedCap = freeCap*(1-k31^2);
negativeMagnitude = 4.4e-9*13.7/7.5;

coreArea = width*coreHeight;
patchArea = width*patchHeight;
coreI = width*coreHeight^3/12;
offset = (coreHeight+patchHeight)/2;
patchI = width*patchHeight^3/12 + patchArea*offset^2;
bareEI = coreE*coreI;
bareMass = 2700*coreArea;
patchedMass = bareMass + 2*7900*patchArea;

%% Circuit choices for this design sweep
% The two frequencies come from the supplied narrowband scan labels.
targetHz = [8400 10500];
tunedL = 1./(clampedCap*(2*pi*targetHz).^2);
% 30 and 200 ohm are series-resistance examples in Exercise 3.
layout = ["L";"L";"RL";"RL";"RL";"RC";"RC";"RLC";"RLC";"RLC";"RC";"RLC"];
L1 = tunedL(1);
L2 = tunedL(2);
L = [L1;L2;L1;L1;L2;0;0;L1;L1;L2;0;L1];

R = [0;0;30;200;30;30;200;30;200;30;30;30];
hasNC = layout=="RC" | layout=="RLC";
% invC is the signed series inverse capacitance. Zero omits the capacitor.
invC = -double(hasNC)/negativeMagnitude;
% Second NC design within Exercise 3's suggested series operating range.
invC(11:12) = -1/(1.4*freeCap);
caseLabel = compose("%s, %.0f mH, %g ohm",layout,1000*L,R);
caseLabel(hasNC) = caseLabel(hasNC) + compose(", -%.2f nF",-1e9./invC(hasNC));
disp(table(caseLabel,L,R))

%% Exercise 3: patch modulus and flexural transfer matrices
% Midpoint samples keep the ideal electrical pole off the frequency grid.
frequency = (2.5:5:20000)';
s = 2i*pi*frequency;
n = numel(frequency);
shape = [n numel(L)];
patchE = complex(zeros(shape));
phase = nan(shape);
attenuation = nan(shape);
% Scale moment and shear relative to displacement before taking eigenvalues.
pitch = patchLength+bareLength;
scale = diag([1 1/pitch bareEI/pitch^2 bareEI/pitch^3]);
bare = zeros(4,4,n);
for j = 1:n
    bare(:,:,j) = Tmatrix_with_piezo(imag(s(j)),bareMass,bareEI,bareLength);
end
for h = 1:numel(L)
    Z = R(h) + L(h)*s + invC(h)./s;
    patchE(:,h) = openE*(1-k31^2./(1+s*clampedCap.*Z));
    EI = bareEI + 2*patchI*patchE(:,h);
    for j = 1:n
        patched = Tmatrix_with_piezo(imag(s(j)),patchedMass,EI(j),patchLength);
        cellMatrix = scale\(patched*bare(:,:,j)*scale);
        multipliers = eig(cellMatrix);
        [decay,order] = sort(abs(log(abs(multipliers))));
        % Reciprocal pair nearest the unit circle must agree in decay.
        pair = multipliers(order(1))*multipliers(order(2));
        if abs(pair-1) < 1e-5 || (decay(2)<1e-6 && decay(1)<1e-6) || ...
                (abs(decay(2)-decay(1))<1e-5 && isreal(EI(j)) && decay(1)>1e-6)
            attenuation(j,h) = decay(1);
            phase(j,h) = abs(angle(multipliers(order(1))))/pi;
        end
    end
end

%% Static stability margins and electrical poles (ideal series circuit)
% 1 + s*Cs*Z = Cs*L*s^2 + Cs*R*s + 1 + Cs*invC.
% For L-only the pair is marginal (lossless). Positive R damps this pair.
staticE = shortE*(1+freeCap*invC)./(1+clampedCap*invC);
staticEI = bareEI + 2*patchI*staticE;
stiffnessPoleHz = nan(size(L));
inductive = L>0;
stiffnessPoleHz(inductive) = sqrt((1+clampedCap*invC(inductive))./ ...
    (clampedCap*L(inductive)))/(2*pi);
disp(freeCap*1e9)
disp(table(layout,L,R,staticE/1e9,staticEI,stiffnessPoleHz, ...
    'VariableNames',{'Layout','L_H','R_ohm','StaticPatch_GPa','StaticEI_Nm2','UndampedPole_Hz'}))

%% Lossless band edges: print the first and last stop samples
for h = find(layout=="L").'
    stop = attenuation(:,h)>1e-6;
    first = find(diff([false;stop])==1);
    last = find(diff([stop;false])==-1);
    disp([freeCap*1e9 L(h)])
    disp(table(frequency(first),frequency(last),'VariableNames',{'FirstStop_Hz','LastStop_Hz'}))
end

%% Free capacitance sensitivity with all component values held fixed
% Point 2 fits the switching change at 6.70 nF and the TM ON branch at 6.934 nF.
capNF = [6.70; 6.934; 7.00];
testCap = capNF*1e-9;
testCs = testCap*(1-k31^2);
ncGPa = shortE*(negativeMagnitude-testCap)./(negativeMagnitude-testCs)/1e9;
poleHz = 1./(2*pi*sqrt(testCs*tunedL));
marginNF = negativeMagnitude*1e9-capNF;
disp(table(capNF,ncGPa,marginNF,poleHz(:,1),poleHz(:,2), ...
    'VariableNames',{'Patch_nF','NC_GPa','Margin_nF','L1_Hz','L2_Hz'}))

%% Figures
families = ["L" "RL" "RC" "RLC"];
for g = 1:numel(families)
    group = find(layout==families(g));
    figure
    tiledlayout(2,2)
    nexttile
    semilogy(frequency/1000,abs(patchE(:,group))/1e9)
    ylabel('|Patch modulus| (GPa)')
    title(families(g))
    legend(caseLabel(group),'Location','best')
    nexttile
    plot(frequency/1000,angle(patchE(:,group))*180/pi)
    ylabel('Patch modulus phase (deg)')
    nexttile
    plot(phase(:,group),frequency/1000)
    xlabel('|Re(ka)| / pi')
    ylabel('Frequency (kHz)')
    nexttile
    plot(frequency/1000,attenuation(:,group))
    ylabel('Least attenuation (Np/cell)')
    xlabel('Frequency (kHz)')
end
