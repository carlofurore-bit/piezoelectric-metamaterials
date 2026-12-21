%% Static reference for the travelling-shunt study
% Run from this option folder. All diagrams use a 72 mm observation cell.
% First remove the patches, then add all OC, then repeat OC / OC / NC.
a = 0.072;
mu = linspace(0,pi,121);
D0 = 70e9*0.020*0.001^3/12;
m0 = 0.054;
m1 = 0.370;
patchI = 0.020*0.001^3/12 + 0.020*0.001*0.001^2;
k31 = 0.351;
Ct = 6.7;
Cn = 4.4*13.7/7.5;
Eoff = 62e9/(1-k31^2);
Eon = 62e9*(Cn-Ct)/(Cn-Ct*(1-k31^2));
Doff = D0 + 2*Eoff*patchI;
Don = D0 + 2*Eon*patchI;

%% Bare beam: fold the analytical travelling wave into the first zone
frequency = (0:5:14000)';
k = sqrt(2*pi*frequency*sqrt(m0/D0));
folded = acos(cos(k*a))/pi;
figure
tiledlayout(1,2)
nexttile
plot(k,frequency/1000)
xlabel('Wavenumber (rad/m)')
ylabel('Frequency (kHz)')
title('Uniform aluminium beam')
nexttile
plot(folded,frequency/1000)
xlabel('Folded phase / pi')
ylabel('Frequency (kHz)')
title('Same beam viewed every 72 mm')

%% Static plane-wave expansion, as in the frozen calculation in Point 6
% Each column of each band array represents one Bloch phase.
uniform = staticBands(mu,a,D0,m0,m0,[D0 D0 D0]);
allOff = staticBands(mu,a,D0,m0,m1,[Doff Doff Doff]);
frozen = staticBands(mu,a,D0,m0,m1,[Doff Doff Don]);
% The published benchmark used by the original travelling-wave calculation.
high = D0+2*62e9*patchI;
low = high*(1-0.275)/(1+0.275);
published = staticBands(mu,a,D0,m0,m1,[high high low]);
figure
tiledlayout(2,2)
cases = {uniform,allOff,frozen,published};
labels = ["Bare beam" "All OFF" "OFF OFF ON at 6.7 nF" "Published high high low"];
for j = 1:4
    bands = cases{j};
    nexttile
    plot(mu/pi,bands'/1000,'Color',[0 0.35 0.65])
    xlim([0 1])
    ylim([0 14])
    xlabel('Folded phase / pi')
    ylabel('Frequency (kHz)')
    title(labels(j))
    upper = min(bands(2:end,:),[],2);
    lower = max(bands(1:end-1,:),[],2);
    % Suppress numerical splittings of less than 1 Hz in the printed list.
    gap = upper-lower>1 & lower<14000;
    disp(labels(j))
    disp(table(lower(gap),upper(gap),'VariableNames',{'Lower_Hz','Upper_Hz'}))
end

function bands = staticBands(mu,a,D0,m0,m1,rigidity)
p = (-120:120)';
difference = p-p.';
width = 0.022/a;
argument = pi*width*difference;
window = width*ones(size(argument));
nz = argument~=0;
window(nz) = width*sin(argument(nz))./argument(nz);
mass = m0*eye(numel(p));
D = D0*eye(numel(p));
for j = 1:3
    span = window.*exp(-2i*pi*difference*(j-0.5)/3);
    mass = mass + (m1-m0)*span;
    D = D + (rigidity(j)-D0)*span;
end
bands = zeros(10,numel(mu));
for j = 1:numel(mu)
    k = (mu(j)+2*pi*p)/a;
    K = (k.^2*(k.^2).').*D;
    values = sort(real(eig(K,mass)));
    bands(:,j) = sqrt(max(values(1:10),0))/(2*pi);
end
end
