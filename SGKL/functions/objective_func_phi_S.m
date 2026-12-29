%% Alternating Optimization part 2(fminunc part)
function [f,g] = objective_func_phi_S(phi,L,U,V,Y,X,ite_main, s0, eta_mu, eta_s ,eta_w , Select, eta_y, N_vect)
% Calculate objective f
f = f_phi(phi,L, U,V,Y,X,ite_main, s0, eta_mu, eta_s ,eta_w , Select, eta_y);
if nargout > 1 % gradient required
    g = grad_phi(phi,U,V,Y,X,ite_main,eta_mu,eta_s,eta_w,Select,eta_y, N_vect);
end


%%
end
function func_phi=f_phi(phi,L, U,V,Y,X,ite_main, s0, eta_mu, eta_s ,eta_w , Select, eta_y)

M=size(Y,1);
subdic=length(phi)/2;
mu=phi(1:subdic);
s=phi(subdic+1:length(phi));

f3=0;
f4=0;

for m=1:M 
    D{m,1}=Gfunction(phi,1,m, U,V);
    Ss=Select(m,:);

    for i=1:size(Ss,2)
        try 
            f3=f3+norm(Ss{i}*Y{m,1}(:,i)-Ss{i}*D{m,1}*X{m,ite_main}(:,i))^2;
        catch
        end
    end

    f4=f4+trace(X{m,ite_main}' * D{m,1}' * sparse(L{m}) * D{m,1} * X{m,ite_main});
end

func_phi=eta_mu*sum( (mu).^2 )+ eta_s*sum( (s-s0).^2)+ eta_w*f3 + eta_y*f4;
end




function grad_func_phi=grad_phi(phi,U,V,Y,X,ite_main,eta_mu,eta_s,eta_w,Select,eta_y, N_vect)

M=size(Y,1);
subdic=length(phi)/2;
%% Gradient of first term f12
Ni=[];

global kernelNumber
switch kernelNumber
    case 1
        a=[0;0.25;];
    case 2
        a=[0;0;0.25;0.25];
    case 3
        a=[0;0;0;0.25;0.25;0.25];
    case 4
        a=[0;0;0;0;0.25;0.25;0.25;0.25];
    case 5
        a=[0;0;0;0;0;0.25;0.25;0.25;0.25;0.25];
end


for i=1:2*subdic
    if i<=subdic
        Ni=[Ni;eta_mu];
    end
    if i>subdic
        Ni=[Ni;eta_s];
    end
end
Ni=diag(Ni);
gradf12=2*Ni*(phi-a);

%% Gradient of second term f3
sum_gradf3=0;
for m=1:M
    reduced_gradf3=[];
    jnm=0;
    UmT=zeros(N_vect(m)*subdic,N_vect(m)*subdic); %for eigenvector^T
    for i=1:subdic
        UmT(1+jnm:N_vect(m)+jnm,1+jnm:N_vect(m)+jnm)=U{m,1}';
        jnm=jnm+N_vect(m);
    end
    A=[];
    for i=1:size(Select,2)
        try
            A=Select{m,i}*Y{m,1}(:,i);  %Selection matrix times given sample(or samples)
            B=Select{m,i}*U{m,1};   %Selection matrix times eigenvector

            C=UmT*X{m,ite_main}(:,i);%eigenvector^T times coefficient vector(or matrix)

            gradf3_gmphi=2*(B'*B)*Gfunction(phi,2,m, U,V)*(C*C')-2*B'*A*C';
            jnm=0;
            for j=1:subdic
                for i=1:N_vect(m)
                    reduced_gradf3(i+jnm)=gradf3_gmphi(i,i+jnm);
                end
                jnm=jnm+N_vect(m);
            end
            gmphi_phi=Gmphi_phi(phi,m,U,V, N_vect);
            gradf3=reduced_gradf3*gmphi_phi;
            sum_gradf3=sum_gradf3+gradf3;
        catch
        end
    end
end

%% f4
sum_gradf4=0;
for m=1:M
    reduced_gradf4=[];
    jnm=0;
    UmT=zeros(N_vect(m)*subdic,N_vect(m)*subdic); %for eigenvector^T
    for i=1:subdic
        UmT(1+jnm:N_vect(m)+jnm,1+jnm:N_vect(m)+jnm)=U{m,1}';
        jnm=jnm+N_vect(m);
    end
    B=U{m,1}' * (U{m,1}*diag(V{m,1})*(U{m,1}^-1)) * U{m,1};
    A=X{m,ite_main}' * UmT;
    gradf4_gmphi=B * Gfunction(phi,2,m, U,V) * (A') * A;
    jnm=0;
    for j=1:subdic
        for i=1:N_vect(m)
            reduced_gradf4(i+jnm)=gradf4_gmphi(i,i+jnm);
        end
        jnm=jnm+N_vect(m);
    end
    gmphi_phi=Gmphi_phi(phi,m,U,V, N_vect);
    gradf4=reduced_gradf4*gmphi_phi;
    sum_gradf4=sum_gradf4+gradf4;

end
%% Gradient vector which is summation of f12 and f3

grad_func_phi=gradf12+eta_w*sum_gradf3' + eta_y*sum_gradf4' ;
end
function Gmphi_phii=Gmphi_phi(phi,m,U,V, N_vect)
subdic=length(phi)/2;
    Gmu=zeros(subdic*N_vect(m),subdic);
    Gsig=zeros(subdic*N_vect(m),subdic);
    jnm=0;
    for i=1:subdic
        for j=1:N_vect(m)
        G_mu(j)=(2*(V{m,1}(j)-phi(i))./phi(i+subdic)^2)*exp(-(V{m,1}(j)-phi(i)).^2/phi(i+subdic)^2);
        G_sig(j)=(2*(V{m,1}(j)-phi(i)).^2/phi(i+subdic)^3)*exp(-(V{m,1}(j)-phi(i)).^2/phi(i+subdic)^2);
        end
        Gmu(1+jnm:N_vect(m)+jnm,i)=G_mu;
        Gsig(1+jnm:N_vect(m)+jnm,i)=G_sig;
        jnm=jnm+N_vect(m);
    end
    Gmphi_phii=[Gmu Gsig];
end
     