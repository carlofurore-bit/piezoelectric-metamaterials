%% Compare the available modulation scans over their recorded time window
addpath(fullfile('..','Point 2'))
folder = fullfile('..','..','Project-20261123','Data Nonreciprocal','Data Nonreciprocal');
labels = ["freezed","1000minus","1000plus","2000minus","2000plus","3000minus","3000plus", ...
    "narrow8p4kHz_2000minus","narrow8p4kHz_2000plus","narrow10p5kHz_2000minus","narrow10p5kHz_2000plus"];
levels = zeros(numel(labels),2);
earlyLevel = zeros(size(levels));
for j = 1:numel(labels)
    data = readuff(fullfile(folder,"Scan_time_"+labels(j)+".unv"));
    records = data(4:end);
    ids = cellfun(@(r) r.rspNode,records);
    [ok,index] = ismember(ids,data{3}.nodeN);
    assert(all(ok))
    x = data{3}.x(index);
    time = records{1}.x(:);
    velocity = zeros(numel(time),numel(records));
    for h = 1:numel(records)
        velocity(:,h) = records{h}.measData(:);
    end
    % Preserve the high-X entrance convention established with the uniform scans.
    near = x>=0.480 & x<=0.576;
    far = x>=0 & x<=0.096;
    spectrum = fft(velocity-mean(velocity,1),[],1);
    f = (0:numel(time)-1)'/(numel(time)*records{1}.dx);
    for c = 1:2
        carriers = [8400 10500];
        % Match the numerical record duration and evaluate the exact carrier.
        early = time<0.006;
        basis = exp(-2i*pi*carriers(c)*time(early));
        earlySpectrum = basis.'*(velocity(early,:)-mean(velocity(early,:),1));
        earlyLevel(j,c) = 10*log10(mean(abs(earlySpectrum(far)).^2)/mean(abs(earlySpectrum(near)).^2));
        [~,bin] = min(abs(f-carriers(c)));
        levels(j,c) = 10*log10(mean(abs(spectrum(bin,far)).^2)/mean(abs(spectrum(bin,near)).^2));
    end
end
disp(table(labels',levels(:,1),levels(:,2),'VariableNames',{'Scan','At8p4kHz_dB','At10p5kHz_dB'}))
disp(table(labels',earlyLevel(:,1),earlyLevel(:,2),'VariableNames',{'Scan','Early8p4kHz_dB','Early10p5kHz_dB'}))
figure
bar(categorical(labels(1:7),labels(1:7)),levels(1:7,:))
ylabel('Far/near velocity level (dB)')
legend('8.4 kHz','10.5 kHz')

