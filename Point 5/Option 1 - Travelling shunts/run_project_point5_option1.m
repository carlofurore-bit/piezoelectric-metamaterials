%% Travelling shunts: spatial and temporal plane waves followed by FDTD
% Published stiffness benchmark: 62.30 GPa high state and 27.5% contrast.
% Laboratory switching connects or disconnects a fixed NC shunt; OFF is OC.
% Supplied Marconi et al., Fig. 1 and p.2; course Exercises 3-5.
pitch = 0.024;
cellLength = 3*pitch;
bareD = 70e9*0.020*0.001^3/12;
highD = bareD + 2*62e9*(0.020*0.001^3/12 + 0.020*0.001*0.001^2);
modulation = 0.275;
meanD = highD/(1+modulation);
bareMass = 0.054;
patchedMass = 0.370;
fm = 2000;
phaseValues = linspace(-pi,pi,49);
wavePoints = [];
growth = zeros(numel(phaseValues),2);
for direction = [-1 1]
    for step = 1:numel(phaseValues)
        phase = phaseValues(step);
        [points,growth(step,(direction+3)/2)] = planeWaves(phase,direction*fm,cellLength,bareD,meanD,modulation,bareMass,patchedMass,120,3);
        wavePoints = [wavePoints; points repmat(direction,size(points,1),1)];
    end
end
figure
tiledlayout(1,2)
for direction = [-1 1]
    nexttile
    selected = wavePoints(:,4)==direction;
    scatter(wavePoints(selected,1),wavePoints(selected,2)/1000,10,wavePoints(selected,3),'filled')
    xlabel('Dominant extended wavenumber (rad/m)')
    ylabel('Frequency (kHz)')
    title(sprintf('Modulation %+d kHz',direction*fm/1000))
    clim([0 1])
    colorbar
end

%% Central differences for m*w_tt = -(D*w_xx)_xx, with clamped ends
carriers = [8400 10500];
directions = [-1 1];
figure
tiledlayout(2,2)
level = zeros(2,2);
for c = 1:2
    for d = 1:2
        [time,entrance,exitVelocity,carrierLevel] = flexuralPulse(carriers(c),directions(d)*fm,bareD,meanD,modulation,bareMass,patchedMass,0.0005);
        % Compare carrier power in the first and last four pitches.

        level(c,d) = carrierLevel;
        nexttile
        plot(time*1000,[entrance exitVelocity])
        xlabel('Time (ms)')
        ylabel('Velocity (m/s per 1 Nm peak-scale burst)')
        title(sprintf('Carrier %.1f kHz, modulation %+d kHz',carriers(c)/1000,directions(d)*2))
        legend('Entrance','Exit')
    end
end
disp(table(carriers',level(:,1),level(:,2),'VariableNames',{'Carrier_Hz','Minus2kHz_dB','Plus2kHz_dB'}))

%% Measured modulation tests
disp(max(growth,[],1))
compare_modulation_scans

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

function [time,entrance,exitVelocity,carrierLevel] = flexuralPulse(fc,fm,bareD,meanD,alpha,m0,m1,dx)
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
carrierLevel = 10*log10(mean(abs(coherentField(lastFour)).^2)/mean(abs(coherentField(firstFour)).^2));
end


