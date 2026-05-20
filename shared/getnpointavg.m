function avgdata = getnpointavg(data,numpoints)

N1 = size(data,1); N2 = size(data,2);

avgdata = NaN(N1,N2-numpoints+1);
for i = 1:N2+1-numpoints,
    datai = data(:,i:i+numpoints-1);
    dataimean = mean(datai,2);
    avgdata(:,i) = dataimean;
end
