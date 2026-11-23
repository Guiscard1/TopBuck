% ==================================KS函数设置===========================
fKS = @(p,v)max(v)+log(sum(exp(p*(v-max(v)))))/p;% KS aggregation function
dKS = @(p,v,dv)sum(exp(p.*(v-max(v)))'.*dv,2)./sum(exp(p.*(v-max(v))));% derivative of the KS function
% ==================================KSmin函数设置===========================
fminKS = @(p,v)min(v)-log(sum(exp(-p*(v-min(v)))))/p;% KS aggregation function
dminKS = @(p,v,dv)sum(exp(p.*(v-min(v)))'.*dv,2)./sum(exp(-p.*(v-min(v))));% derivative of the KS function
fminKS = @(p,v) -log(sum(exp(-p*(v))))/p;% KS aggregation function
% ==================================KS2 函数设置===========================
fKS2 = @(p,v) log(sum(exp(p*(v))))/p;% KS aggregation function
dKS2 = @(p,v,dv)sum(  exp(p.*(v))'.*dv,2 )./sum(exp(p.*(v)));% derivative of the KS function
% =================================PN 聚合函数设置===========================
fPNormM =@(p,v) (sum(v.^p)./numel(v) ).^(1./p);
fPNormLocalV = @(p,v) (sum(v.^p)./numel(v) ).^(1./p);
dPNorm = @(p,v,dv) (sum(v.^(p-1).*dv,2));
% =================================PN 聚合函数设置===========================
fPNormM =@(p,v) (sum(v.^p)./numel(v) ).^(1./p);
fPNormLocalV = @(p,v) (sum(v.^p)./numel(v) ).^(1./p);
% =================================P-norm 聚合函数设置===========================
fPNormN =@(p,v) (sum(v.^p)).^(1./p);
dfPNormN = @(p,v,dv) fPNormN(p,v).^(1-p).*(sum((v.^(p-1))'.*dv,2));
%% ==============================投影函数==================================
prj = @(v,eta,beta) (tanh(beta*eta)+tanh(beta*(v(:)-eta)))./...
    (tanh(beta*eta)+tanh(beta*(1-eta)));                                   % relaxed Heaviside projection
deta = @(v,eta,beta) -beta*csch(beta).*sech(beta*(v(:)-eta)).^2 .* ...
    sinh(v(:)*beta).*sinh((1-v(:))*beta);                                  % projection eta-derivative
dprj = @(v,eta,beta) beta*(1-tanh(beta*(v-eta)).^2)./...
    (tanh(beta*eta)+tanh(beta*(1-eta))); 
