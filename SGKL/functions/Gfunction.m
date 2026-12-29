%% Obtaining Graph kernel and 
%% Subdictionary matrix which is U*GraphKernel*U'
function [GMphi,vis_g_func]=Gfunction(phi,select,m, U,V)
subdic=length(phi)/2;

 GMphi=[];
for i=1:subdic
    g_func=exp(-(V{m,1}-phi(i)).^2/(phi(i+subdic)^2));
    vis_g_func{i,:}=g_func;
    gfunc=diag(g_func);

    if select==1  %Return a subdictionary gLfunc=U*gfunc*U'
        gLfunc=U{m,1}*gfunc*U{m,1}';
        GMphi=[GMphi gLfunc];
        
    else          %Return only GraphKernel=gfunc
        GMphi=[GMphi gfunc];
    end
end

    