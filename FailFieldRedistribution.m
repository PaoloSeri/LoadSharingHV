function Eik = FailFieldRedistribution(V,r0,r1,N,xk)

dr = (r1-r0)/N; %Thickness of single element
ri = r0 + dr/2 + (dr .* [0:N-1]); %Center radii of elements
r = linspace(r0,r1,1e3); %radii

Ei = V./(r .* log(r1/r0)); %Field without failures

K = 0;
for i = 1:length(xk)
idx = find(r>ri(xk(i))-dr/2 & r<ri(xk(i))+dr/2);
K = K + trapz(r(idx),Ei(idx));
end

Csi = trapz(r,Ei) ./ (trapz(r,Ei) - K);
Eik = Csi .* Ei;

Eik = Eik(round(1e3/N .* [1:N] - 1e3/N/2));
Eik(xk) = 0;

end