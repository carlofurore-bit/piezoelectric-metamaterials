function result = measuredBranch(filename,frequency,step)
data = readuff(filename);
nodes = data{3};
records = data(4:end);
ids = cellfun(@(r) r.rspNode,records);
[found,order] = ismember(nodes.nodeN,ids);
assert(all(found) && numel(unique(ids))==numel(records))
time = records{1}.x;
dt = records{1}.dx;
velocity = zeros(numel(order),numel(time));
for j = 1:numel(order)
    r = records{order(j)};
    assert(r.rspDir==3 && isequal(r.x,time))
    velocity(j,:) = r.measData(:).';
end
[x,order] = sort(nodes.x);
velocity = velocity(order,:);
spacing = diff(x);
assert(all(spacing>0) && all(isfinite(velocity),'all'))
weights = [spacing(1);spacing(1:end-1)+spacing(2:end);spacing(end)]/2;
velocity = velocity-mean(velocity,2);
spectrum = fft(velocity,[],2);
bin = round(frequency*numel(time)*dt);
assert(all(abs(bin/(numel(time)*dt)-frequency)<1e-6))
k = (-600:step:600)';
amplitude = abs(exp(-1i*k*x.')*(weights.*spectrum(:,bin+1)));
[~,peak] = max(amplitude,[],1);
result.k = abs(k(peak));
result.resolution = 2*pi/(x(end)-x(1));
end
