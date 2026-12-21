%% Basic point 4. Experimental and numerical comparison on 24 patch pitches
% Run in Point 4. The project supplies uniform OFF and ON measurements.
addpath(fullfile('Point 1'))
addpath(fullfile('Point 2'))
folder = fullfile('..','Project-20261123','Data Nonreciprocal','Data Nonreciprocal');
frequency = (15:240)'*(200000/3000);
off = scanSpectrum(fullfile(folder,'Scan_time_off.unv'),frequency);
on = scanSpectrum(fullfile(folder,'Scan_time_on.unv'),frequency);
names = ["OC (OFF)" "NC (ON)"];
width = 20e-3;
height = 1e-3;
patchLength = 22e-3;
pitch = 24e-3;
count = 24;
halfGap = (pitch-patchLength)/2;
coreE = 70e9;
shortE = 62e9;
coreI = width*height^3/12;
patchI = coreI + width*height*height^2;
bareEI = coreE*coreI;
bareMass = 2700*width*height;
patchedMass = bareMass + 2*7900*width*height;
% Common switching fit, TM ON-only optimum and upper bound.
Ct = 6.7e-9;
testCt = [6.934 7.0]*1e-9;
testCs = testCt*(1-0.351^2);
Cs = Ct*(1-0.351^2);
ratio = 7.5/13.7;
Cn = 4.4e-9/ratio;
% Point 3 impedance law evaluated for the actual series NC (no added R or L).
openE = shortE/(1-0.351^2);
patchE = [openE shortE*(Cn-Ct)/(Cn-Cs) shortE*(Cn-testCt)./(Cn-testCs)];
caseNames = [names "NC 6.934 nF" "NC 7.00 nF"];
% Supplement Eq. S9: finite bias resistor in the NC synthesizer.
s = 2i*pi*frequency;
biasE = shortE*(1+s*ratio*1e6.*(Cn-Ct))./(1+s*ratio*1e6.*(Cn-Cs));
biasDifference = 100*abs(biasE-patchE(2))./patchE(2);

%% One cell and finite array with outgoing waves in the bare leads
n = numel(frequency);
decay = zeros(n,numel(caseNames));
finiteRatio = zeros(n,numel(caseNames));
finiteK = zeros(n,numel(caseNames));
cellPhase = zeros(n,numel(caseNames));
fluxError = zeros(n,numel(caseNames));
coordinateSets = {off.x,on.x,on.x,on.x};
for h = 1:numel(caseNames)
    x = coordinateSets{h};
    simulatedField = complex(zeros(numel(x),n));
    for j = 1:n
        omega = 2*pi*frequency(j);
        patchedEI = bareEI+2*patchI*patchE(h);
        k = sqrt(omega*sqrt(bareMass/bareEI));
        scale = diag([1 k bareEI*k^2 bareEI*k^3]);
        gap = Tmatrix_with_piezo(omega,bareMass,bareEI,halfGap);
        patch = Tmatrix_with_piezo(omega,patchedMass,patchedEI,patchLength);
        cellMatrix = scale\(gap*patch*gap*scale);
        lambda = eig(cellMatrix);
        [decay(j,h),mode] = min(abs(log(abs(lambda))));
        cellPhase(j,h) = abs(angle(lambda(mode)))/pi;
        % Unit incident wave; propagating and evanescent waves in both leads.
        % With exp(i*omega*t), right-going waves have exp(-i*k*x).
        incident = [1;-1i;1;-1i];
        leftModes = [1 1;1i 1;1 -1;1i -1];
        rightModes = [1 1;-1i -1;1 -1;-1i 1];
        % Solve all cell interfaces simultaneously to avoid a 24th matrix power.
        interfaces = 4*(count+1);
        system = spalloc(interfaces+4,interfaces+4,24*count+40);
        rhs = zeros(interfaces+4,1);
        system(1:4,1:4) = eye(4);
        system(1:4,interfaces+(1:2)) = -leftModes;
        rhs(1:4) = incident;
        for cellNo = 1:count
            previous = 4*(cellNo-1)+(1:4);
            current = previous+4;
            system(current,previous) = -cellMatrix;
            system(current,current) = eye(4);
        end
        finalRows = interfaces+(1:4);
        system(finalRows,interfaces-3:interfaces) = eye(4);
        system(finalRows,interfaces+(3:4)) = -rightModes;
        solution = system\rhs;
        fluxError(j,h) = abs(abs(solution(interfaces+1))^2+abs(solution(interfaces+3))^2-1);
        states = reshape(solution(1:interfaces),4,[]);
        field = zeros(numel(x),1);
        for node = 1:numel(x)
            cellIndex = min(floor(x(node)/pitch),count-1);
            distance = x(node)-cellIndex*pitch;
            if distance <= halfGap
                local = Tmatrix_with_piezo(omega,bareMass,bareEI,distance);
            elseif distance <= halfGap+patchLength
                local = Tmatrix_with_piezo(omega,patchedMass,patchedEI,distance-halfGap)*gap;
            else
                local = Tmatrix_with_piezo(omega,bareMass,bareEI,distance-halfGap-patchLength)*patch*gap;
            end
            field(node) = local(1,:)*scale*states(:,cellIndex+1);
        end
        simulatedField(:,j) = field;
    end
    [finiteRatio(:,h),finiteK(:,h)] = spatialMeasures(x,simulatedField,pitch,count);
end

%% Compare the same observables in simulation and experiment
comparisonBand = frequency>=9000 & frequency<=13000;
cellK = (2-cellPhase)*pi/pitch;
ref = readtable(fullfile('..','Point 2','point2_model_wavenumbers.csv'));
fem = interp1(ref.Hz,[ref.FEM_OC ref.FEM_NC67],frequency(comparisonBand));
observed = [off.k on.k];
differenceTM = median(abs(cellK(comparisonBand,1:2)-observed(comparisonBand,:)),1);
differenceFinite = median(abs(finiteK(comparisonBand,1:2)-observed(comparisonBand,:)),1);
differenceFEM = median(abs(fem-observed(comparisonBand,:)),1);
disp(table(names',differenceTM',differenceFinite',differenceFEM', ...
    'VariableNames',{'State','CellMedianError_rad_m','FiniteMedianError_rad_m','COMSOLMedianError_rad_m'}))
% All three ON predictions use the same positions and recorded velocities.
onResidual = finiteK(comparisonBand,2:4)-on.k(comparisonBand);
disp(table([Ct testCt]'*1e9,median(abs(onResidual))',sqrt(mean(onResidual.^2))', ...
    'VariableNames',{'Patch_nF','MedianAbsoluteError','RMSE_rad_m'}))
disp(max(fluxError,[],'all'))
disp(max(biasDifference(comparisonBand,:),[],1))
% Intervals use common bins and avoid model gap edges.
windows = [4200 5200;6200 6800;9000 13000];
for row = 1:size(windows,1)
    band = frequency>=windows(row,1) & frequency<=windows(row,2);
    disp(windows(row,:))
    disp('Measured OC, NC and finite OC, NC at 6.70, 6.934, 7.00 nF')
    disp(median([off.ratio(band) on.ratio(band) finiteRatio(band,:)],1))
end

%% Relate the point 3 RC designs to the measured NC electronics
% These columns are sensitivity cases, not settings assigned to the ON scan.
designR = [30 200];
designZ = designR-1./(s*Cn);
designE = shortE/(1-0.351^2)*(1-0.351^2./(1+s*Cs.*designZ));
variation = [biasE designE];
correctedK = zeros(nnz(comparisonBand),3);
selected = find(comparisonBand);
for j = 1:numel(selected)
    index = selected(j);
    omega = imag(s(index));
    gap = Tmatrix_with_piezo(omega,bareMass,bareEI,halfGap);
    for v = 1:3
        sectionEI = bareEI+2*patchI*variation(index,v);
        patch = Tmatrix_with_piezo(omega,patchedMass,sectionEI,patchLength);
        multipliers = eig(gap*patch*gap);
        [~,mode] = min(abs(log(abs(multipliers))));
        q = abs(angle(multipliers(mode)))/pi;
        correctedK(j,v) = (2-q)*pi/pitch;
    end
end
disp(Ct*1e9)
disp(table(["Measured circuit, S9";"Design RC 30 ohm";"Design RC 200 ohm"], ...
    median(abs(correctedK-cellK(comparisonBand,2)),1)', ...
    'VariableNames',{'Circuit','MedianPhaseWavenumberChangeFromIdeal_rad_m'}))

%% Figures
figure
tiledlayout(3,1)
nexttile
plot(frequency/1000,decay(:,1:2))
ylabel('Cell decay (Np/cell)')
legend(names)
nexttile
plot(frequency/1000,finiteRatio(:,1:2))
ylabel('Finite far/near (dB)')
nexttile
plot(frequency/1000,[off.ratio on.ratio])
ylabel('Measured far/near (dB)')
xlabel('Frequency (kHz)')
legend('OFF','ON')
figure
tiledlayout(1,2)
for h = 1:2
    nexttile
    f = frequency(comparisonBand)/1000;
    plot(f,observed(comparisonBand,h),'k.')
    hold on
    plot(f,cellK(comparisonBand,h),'-b')
    plot(f,finiteK(comparisonBand,h),'--r')
    plot(f,fem(:,h),':','Color',[0.1 0.5 0.1])
    xlabel('Frequency (kHz)')
    ylabel('|k| (rad/m)')
    title(names(h))
    if h==1
        legend('Measured','Unit cell','Finite array','COMSOL')

    end
end

function scan = scanSpectrum(filename,frequency)
data = readuff(filename);
nodes = data{3};
records = data(4:end);
ids = cellfun(@(r) r.rspNode,records);
[ok,order] = ismember(nodes.nodeN,ids);
assert(all(ok) && numel(unique(ids))==numel(records))
time = records{1}.x;
dt = records{1}.dx;
v = zeros(numel(order),numel(time));
for node = 1:numel(order)
    r = records{order(node)};
    assert(r.rspDir==3 && isequal(r.x,time))
    v(node,:) = r.measData(:).';
end
[x,ix] = sort(nodes.x);
% Treat exported X as local to the 576 mm array. Discard points beyond it.
inside = x>=0 & x<=24*0.024;
rawX = x(inside);
v = v(ix(inside),:);
v = v-mean(v,2);
% In both supplied scans energy first reaches the high-X end.
zones = [rawX<0.096 rawX>=0.480];
arrival = zeros(1,2);
for side = 1:2
    energy = cumsum(mean(v(zones(:,side),:).^2,1));
    first = find(energy>=0.05*energy(end),1);
    arrival(side) = time(first);
end
disp(table(arrival(1)*1000,arrival(2)*1000,'VariableNames',{'LowX_5pct_ms','HighX_5pct_ms'}))
% Use distance from the high-X entrance in experiment and simulation.
scan.x = 0.576-flipud(rawX);
v = flipud(v);
spectrum = fft(v,[],2);
bins = round(frequency*numel(time)*dt);
assert(all(abs(bins/(numel(time)*dt)-frequency)<1e-5))
[scan.ratio,scan.k] = spatialMeasures(scan.x,spectrum(:,bins+1),0.024,24);
end

function [ratio,k] = spatialMeasures(x,field,pitch,count)
near = x < 4*pitch;
far = x >= (count-4)*pitch;
ratio = 10*log10(mean(abs(field(far,:)).^2,1)./mean(abs(field(near,:)).^2,1)).';
dx = diff(x);
weights = [dx(1);dx(1:end-1)+dx(2:end);dx(end)]/2;
grid = (-400:2:400)';
spatial = abs(exp(-1i*grid*x.')*(weights.*field));
[~,peak] = max(spatial,[],1);
k = abs(grid(peak));
end
