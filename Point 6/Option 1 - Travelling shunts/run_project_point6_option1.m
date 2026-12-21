%% Point 6, option 1: matched modulation rates and carrier measurements
% Published stiffness benchmark: 62.30 GPa high state and 27.5% contrast.
% Laboratory switching connects or disconnects a fixed NC shunt; OFF is OC.
addpath(fullfile('..','Point 2'))
folder = fullfile('..','..','Project-20261123','Data Nonreciprocal','Data Nonreciprocal');
states = ["freezed","1000minus","1000plus","2000minus","2000plus","3000minus","3000plus"];
fmHz = [0 -1000 1000 -2000 2000 -3000 3000];
a = 0.072;
bareD = 70e9*0.020*0.001^3/12;
highD = bareD+2*62e9*(0.020*0.001^3/12+0.020*0.001*0.001^2);
alpha = 0.275;
meanD = highD/(1+alpha);
m0 = 0.054;
m1 = 0.370;
k = (0:2:350)';
phases = linspace(-pi,pi,49);
errors = zeros(7,1);
counts = zeros(7,1);
eligible = zeros(7,1);
nearRidge = zeros(7,1);
predictions = cell(7,1);
observations = cell(7,1);
usable = cell(7,1);
probeHz = [8400 10500];
broadbandLevel = zeros(7,2);
figure
tiledlayout(3,3)
for j = 1:7
    [x,t,v] = scanData(fullfile(folder,"Scan_time_"+states(j)+".unv"));
    % Compare the two carrier components in the first 6 ms of each broadband scan.
    early = t<0.006;
    centredVelocity = v-mean(v,2);
    for c = 1:2
        fieldAtCarrier = centredVelocity(:,early)*exp(-2i*pi*probeHz(c)*t(early).');
        entrance = mean(abs(fieldAtCarrier(x<=0.096)).^2);
        outlet = mean(abs(fieldAtCarrier(x>=0.480)).^2);
        broadbandLevel(j,c) = 10*log10(outlet/entrance);
    end
    % X increases from entrance to exit. Positive-time FFT of an outgoing
    % wave has negative spatial phase, hence the positive Fourier kernel.
    F = fft(v-mean(v,2),[],2);
    f = (0:numel(t)-1)/(numel(t)*(t(2)-t(1)));
    band = f>=6000 & f<=14000;
    f = f(band);
    field = spatialSpectrum(x,F(:,band),k);
    [peak,index] = max(field,[],1);
    ridge = k(index);
    points = zeros(0,3);
    Q = 3*double(fmHz(j)~=0);
    for mu = phases
        modes = planeWaves(mu,fmHz(j),a,bareD,meanD,alpha,m0,m1,120,Q);
        points = [points;modes(modes(:,1)>0,:)];
    end
    % Select the largest model Fourier component within 100 Hz of a bin.
    % This choice uses model weight alone. Omit weak measured bins.
    strong = peak>=max(peak)*0.1;
    predicted = nan(size(ridge));
    for b = 1:numel(f)
        candidates = find(abs(points(:,2)-f(b))<=100);
        if ~isempty(candidates)
            [~,best] = max(points(candidates,3));
            predicted(b) = points(candidates(best),1);
        end
    end
    predictions{j} = predicted;
    observations{j} = ridge;
    usable{j} = strong(:);
    matched = isfinite(predicted) & strong(:);
    residual = abs(predicted(matched)-ridge(matched));
    errors(j) = median(residual);
    counts(j) = nnz(matched);
    eligible(j) = nnz(strong);
    nearRidge(j) = mean(residual<=2*pi/(x(end)-x(1)));
    nexttile
    imagesc(f/1000,k,20*log10(max(field/max(peak),1e-8)))
    axis xy
    clim([-35 0])
    hold on
    plot(points(:,2)/1000,points(:,1),'w.','MarkerSize',4)
    title(states(j))
    xlabel('Frequency (kHz)')
    ylabel('Forward k (rad/m)')
end
disp(table(states',eligible,counts,errors,nearRidge,'VariableNames', ...
    {'Scan','StrongBins','MatchedBins','MedianError_rad_m','WithinApertureFraction'}))

disp(table(states',broadbandLevel(:,1),broadbandLevel(:,2),'VariableNames', ...
    {'BroadbandScan','Level8400_dB','Level10500_dB'}))

%% Control: does the switch sign improve a ridge prediction on common bins?
otherSign = [1 3 2 5 4 7 6];
control = zeros(6,3);
for j = 2:7
    paired = otherSign(j);
    both = usable{j} & isfinite(predictions{j}) & isfinite(predictions{paired});
    sameError = abs(predictions{j}(both)-observations{j}(both));
    reverseError = abs(predictions{paired}(both)-observations{j}(both));
    control(j-1,:) = [nnz(both) median(sameError) median(reverseError)];
end
disp(array2table(control,'RowNames',cellstr(states(2:end)), ...
    'VariableNames',{'CommonBins','LabelledMedianError','ReversedMedianError'}))

%% Four finite simulations and four corresponding narrowband scans
reference = readtable('comsol_carrier_fields.csv');
carriers = [8400 10500];
carrierTags = ["8p4" "10p5"];
directions = ["minus" "plus"];
levels = zeros(4,3);
wavenumbers = zeros(4,3);
figure
tiledlayout(2,2)
for c = 1:2
    for d = 1:2
        row = 2*(c-1)+d;
        direction = 2*d-3;
        fc = carriers(c);
        file = "Scan_time_narrow"+carrierTags(c)+"kHz_2000"+directions(d)+".unv";
        [x,t,v] = scanData(fullfile(folder,file));
        early = t<0.006;
        velocity = v(:,early)-mean(v(:,early),2);
        measured = velocity*exp(-2i*pi*fc*t(early).')/nnz(early);
        [levels(row,1),wavenumbers(row,1)] = carrierMeasures(x,measured,k);
        [~,xf,fd] = flexuralPulse(fc,direction*2000,bareD,meanD,alpha,m0,m1,0.0005);
        [levels(row,2),wavenumbers(row,2)] = carrierMeasures(xf,fd,k);
        match = reference.carrier_Hz==fc & reference.sign==direction;
        xc = reference.x_m(match);
        comsol = reference.real_velocity(match)+1i*reference.imag_velocity(match);
        [levels(row,3),wavenumbers(row,3)] = carrierMeasures(xc,comsol,k);
        nexttile
        amplitudes = [spatialSpectrum(x,measured,k) spatialSpectrum(xf,fd,k) spatialSpectrum(xc,comsol,k)];
        plot(k,20*log10(max(amplitudes./max(amplitudes,[],1),1e-8)))
        ylim([-40 0])
        xlabel('Forward k (rad/m)')
        ylabel('Carrier spectrum (dB)')
        title(sprintf('%.1f kHz, modulation %+d kHz',fc/1000,2*direction))
    end
end
legend('Experiment','FDTD','COMSOL')
disp('Rows: 8.4 minus/plus, then 10.5 minus/plus. Columns: measured, FDTD, COMSOL.')
disp(levels)
disp(wavenumbers)

function [level,peakK] = carrierMeasures(x,field,k)
near = x>=0 & x<=0.096;
far = x>=0.480 & x<=0.576+1e-10;
level = 10*log10(mean(abs(field(far)).^2)/mean(abs(field(near)).^2));
[~,i] = max(spatialSpectrum(x,field,k));
peakK = k(i);
end

function amplitude = spatialSpectrum(x,field,k)
dx = diff(x);
weights = [dx(1);dx(1:end-1)+dx(2:end);dx(end)]/2;
amplitude = abs(exp(1i*k*x.')*(weights.*field));
end

function [x,t,v] = scanData(file)
data = readuff(file);
records = data(4:end);
ids = cellfun(@(r) r.rspNode,records);
[ok,index] = ismember(ids,data{3}.nodeN);
assert(all(ok))
[x,order] = sort(0.576-data{3}.x(index));
inside = x>=0 & x<=0.576;
x = x(inside);
order = order(inside);
t = records{1}.x(:).';
v = zeros(numel(x),numel(t));
for j = 1:numel(x)
    record = records{order(j)};
    assert(record.rspDir==3 && isequal(record.x(:).',t))
    v(j,:) = record.measData(:).';
end
end

function [out,maxGrowth] = planeWaves(mu,fm,a,bareD,meanD,alpha,m0,m1,P,Q)
% Spatial Fourier coefficients of the three rectangular patched spans.
p = (-P:P)';
difference = p-p.';
width = 0.022/a;
argument = pi*width*difference;
window = width*ones(size(argument));
nz = argument~=0;
window(nz) = width*sin(argument(nz))./argument(nz);
indicator = zeros(numel(p),numel(p),3);
for j = 1:3
    indicator(:,:,j) = window.*exp(-2i*pi*difference*(j-0.5)/3);
end
mask = sum(indicator,3);
identity = eye(numel(p));
mass = m0*identity+(m1-m0)*mask;
Dmean = bareD*identity+(meanD-bareD)*mask;
if fm==0
    frozen = sign(cos((0:2)*pi/3));
    Dmean = Dmean+meanD*alpha*sum(indicator.*reshape(frozen,1,1,3),3);
end
k = (mu+2*pi*p)/a;
omegaScale = 2*pi*1e4;
curvature = k.^2/omegaScale;
K = (curvature*curvature.').*Dmean;
[V,bands] = eig(K,mass,'vector');
[~,order] = sort(real(bands));
V = V(:,order(1:10));
for j = 1:size(V,2)
    V(:,j) = V(:,j)/sqrt(real(V(:,j)'*mass*V(:,j)));
end
nMode = size(V,2);
q = (-Q:Q)';
A = zeros(nMode*numel(q));
B = A;
for i = 1:numel(q)
    row = (i-1)*nMode+(1:nMode);
    shift = q(i)*2*pi*fm/omegaScale;
    B(row,row) = -2*shift*eye(nMode);
    for j = 1:numel(q)
        col = (j-1)*nMode+(1:nMode);
        n = q(i)-q(j);
        if n==0
            A(row,col) = V'*K*V-shift^2*eye(nMode);
        elseif mod(n,2)~=0
            coeff = 2*sin(n*pi/2)/(pi*n);
            weights = exp(-1i*n*(0:2)*pi/3);
            harmonic = sum(indicator.*reshape(weights,1,1,3),3)*meanD*alpha*coeff;
            A(row,col) = V'*((curvature*curvature.').*harmonic)*V;
        end
    end
end
[U,omega] = polyeig(A,B,-eye(size(A)));
out = zeros(0,3);
maxGrowth = 0;
for j = 1:numel(omega)
    f = real(omega(j))*1e4;
    if f<6000 || f>14000
        continue
    end
    amplitudes = V*reshape(U(:,j),nMode,[]);
    power = abs(amplitudes).^2;
    [strength,index] = max(power(:,Q+1));
    strength = strength/sum(power,'all');
    if strength>0.08
        % exp(-i*omega*t) grows if Im(omega)>0.
        maxGrowth = max(maxGrowth,imag(omega(j))*omegaScale);
        if abs(imag(omega(j)))<=1e-5
            out(end+1,:) = [k(index) f strength];
        end
    end
end
end

function [carrierLevel,arrayX,arrayField] = flexuralPulse(fc,fm,bareD,meanD,alpha,m0,m1,dx)
x = (0:dx:2.4)';
dt = 0.32*dx^2*sqrt(min(m0,m1)/max(bareD,meanD*(1+alpha)));
steps = ceil(0.006/dt);
dt = 0.006/steps;
% Piecewise properties integrated across the nodal control volume.
cover = zeros(numel(x),3);
for j = 0:23
    left = 0.691+j*0.024;
    overlap = max(0,min(x+dx/2,left+0.022)-max(x-dx/2,left));
    group = mod(j,3)+1;
    cover(:,group) = cover(:,group)+overlap/dx;
end
fraction = sum(cover,2);
% Put the driven 22 mm patch pair next to the left clamp. The scan does
% not specify its precise offset or actuation magnitude.
actuator = max(0,min(x+dx/2,0.022)-max(x-dx/2,0))/dx;
actuator(1) = 1;
mass = m0+(m1-m0)*(fraction+actuator);
% Eight switch patterns: precompute interface curvature compliances.
D = zeros(numel(x),8);
for i = 0:7
    high = double(bitget(i,1:3));
    local = meanD*(1+alpha*(2*high-1));
    D(:,i+1) = 1./((1-fraction-actuator)/bareD + cover*(1./local.') + actuator/(meanD*(1+alpha)));
end
t = (0:steps-1)'*dt;
switches = cos(2*pi*fm*t+(0:2)*pi/3)>=0;
pattern = 1+switches*[1;2;4];
duration = 21/fc;
arg = 2*pi*t/duration;
force = sin(2*pi*fc*t).*(1-1.93*cos(arg)+1.29*cos(2*arg)-0.388*cos(3*arg)+0.028*cos(4*arg))/4.636;
force(t>=duration) = 0;
% A normalized 1 Nm distributed actuator moment enters the beam weak form.
current = zeros(size(x));
previous = current;
moment = current;
[~,sourceProbe] = min(abs(x-0.738));
[~,exitProbe] = min(abs(x-1.218));
stride = max(1,round(2e-6/dt));
time = t(1:stride:end);
entrance = zeros(size(time));
exitVelocity = entrance;
coherentField = complex(zeros(size(x)));
for i = 1:steps
    moment(2:end-1) = D(2:end-1,pattern(i)).*diff(current,2)/dx^2;
    moment(1) = 2*D(1,pattern(i))*current(2)/dx^2;
    moment(end) = 2*D(end,pattern(i))*current(end-1)/dx^2;
    moment = moment-actuator*force(i);
    accel = -diff(moment,2)./(dx^2*mass(2:end-1));
    following = current;
    following(2:end-1) = 2*current(2:end-1)-previous(2:end-1)+dt^2*accel;
    if mod(i-1,stride)==0
        j = (i-1)/stride+1;
        coherentField = coherentField+(following-previous)/(2*dt)*exp(-2i*pi*fc*time(j));
        entrance(j) = (following(sourceProbe)-previous(sourceProbe))/(2*dt);
        exitVelocity(j) = (following(exitProbe)-previous(exitProbe))/(2*dt);
    end
    previous = current;
    current = following;
end
firstFour = x>=0.690 & x<0.786;
lastFour = x>=1.170 & x<=1.266;
active = x>=0.690 & x<=1.266;
arrayX = x(active)-0.690;
arrayField = coherentField(active)/numel(time);
carrierLevel = 10*log10(mean(abs(coherentField(lastFour)).^2)/mean(abs(coherentField(firstFour)).^2));
end




