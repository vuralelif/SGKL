function [phi,Dnew,Yresult,X,history,zHistory]=computeSGKLmodel(M, U,V ,Y,L_tilda,L,ite_main, eta_w, N_vect,  Select ,eta_y, eta_c ,eta_x,eta_mu,eta_s)

R=1;
ite=1;

phi_inits=abs(randn(1,1000));

interval1=phi_inits(phi_inits>0 & phi_inits<0.1);
interval2=phi_inits(phi_inits>0.1 & phi_inits<0.2);
interval3=phi_inits(phi_inits>0.2 & phi_inits<0.3);
interval4=phi_inits(phi_inits>0.3 & phi_inits<0.45);
interval5=phi_inits(phi_inits>0.2 & phi_inits<0.3);

global kernelNumber
s0=[0.25;0.25;0.25;0.25;0.25];
s0=s0(1:kernelNumber);
switch kernelNumber
    case 1
        phi_init=[interval4(1);interval5(5)'];
    case 2
        phi_init=[interval3(1);interval4(1);interval5(4:5)'];
    case 3
        phi_init=[interval2(1);interval3(1);interval4(1);interval5(3:5)'];
    case 4
        phi_init=[interval1(1);interval2(1);interval3(1);interval4(1);interval5(2:5)'];
    case 5
        phi_init=[interval1(1);interval2(1);interval3(1);interval4(1);interval4(1)+0.1;interval5(2:5)';interval5(5)];
end
subdic =length(phi_init)/2;


for m=1:M
    Dnew{m,1}=Gfunction(phi_init,1,m, U,V); 
end
phi=phi_init;
x0=phi;

%% ADMM defaults
QUIET    = 1;
MAX_ITER = 50;
ABSTOL   = 1e-4;
RELTOL   = 1e-2;
rho=5000;
alpha=1;
RandomInit=1;

while(1)

    %% Step_1 : Optimize X
    for m=1:M
        %% initilization
        if RandomInit
            x = randn(size(Dnew{m},2),size(L_tilda{m},1));
            z = zeros(size(Dnew{m},2),1);
            u = zeros(size(Dnew{m},2),1);
        else
            x=xInit; 
            z = zeros(size(Dnew{m},2),1);
            u = zeros(size(Dnew{m},2),1);
        end

        XX=x;
        for kk=1:2 
            for i=1:size(L_tilda{m},1) 
                XX(:,i)=XX(:,i)*0;
                c_L_Tilda=2*XX*(L_tilda{m,ite_main} -diag(diag(L_tilda{m,ite_main})) );
                c_L_Tilda=c_L_Tilda(:,i);
                A_L_Tilda=speye(size(Dnew{m},2),size(Dnew{m},2));
                for counter=1:MAX_ITER

                    if ~QUIET
                        fprintf('%3s\t%10s\t%10s\t%10s\t%10s\t%10s\n', 'iter', ...
                            'r norm', 'eps pri', 's norm', 'eps dual', 'objective');
                    end
                    x=xUpdater(Dnew{m},Select{ite_main}{m,i},L{m},rho,eta_w,eta_y,u,z,Y{m}(:,i),L_tilda{m,ite_main},eta_c,c_L_Tilda,A_L_Tilda);

                    zold=z;
                    x_hat = alpha*x + (1 - alpha)*zold;
                    lambda=eta_x;
                    z = shrinkage(x_hat + u, lambda/rho);
                    zHistory{m,R}=z;
                    zHistoryHolder=z;
                    u = u + (x_hat - z);
                    history{m,R,i}.r_norm(counter)  = norm(x - z,'fro');
                    history{m,R,i}.s_norm(counter)  = norm(-rho*(z - zold),'fro');

                    history{m,R,i}.eps_pri(counter) = sqrt(size(L_tilda{m},1))*ABSTOL + RELTOL*max(norm(x,'fro'), norm(-z,'fro'));
                    history{m,R,i}.eps_dual(counter)= sqrt(size(L_tilda{m},1))*ABSTOL + RELTOL*norm(rho*u,'fro');
                    if ~QUIET
                        fprintf('%3d\t%10.4f\t%10.4f\t%10.4f\t%10.4f\t%10.2f\n', counter, ...
                            history{m,R,i}.r_norm(counter), history{m,R,i}.eps_pri(counter), ...
                            history{m,R,i}.s_norm(counter), history{m,R,i}.eps_dual(counter), 1);
                    end

                    if (history{m,R,i}.r_norm(counter) < history{m,R,i}.eps_pri(counter) && ...
                            history{m,R,i}.s_norm(counter) < history{m,R,i}.eps_dual(counter))
                        break;
                    end

              end
                XX(:,i)=z;
               
            end
        end
        X{m,ite_main}=XX;
    end


    %% Step 2: Dictionary update
    A = [];
    b = [];
    Aeq = [];
    beq = [];
 
    lb = [0.01;0.01;0.01;0.2;0.2;0.2];
    ub = [1.8;1.8;1.8;0.3;0.3;0.3];
    switch kernelNumber
        case 1
            lb = [0.01;0.2];
            ub = [1.8;0.3];

        case 2
            lb = [0.01;0.01;0.2;0.2];
            ub = [1.8;1.8;0.3;0.3;];
        case 3
            lb = [0.01;0.01;0.01;0.2;0.02;0.02];
            ub = [1.8;1.8;1.8;0.3;0.3;0.3];
        case 4
            lb = [0.01;0.01;0.01;0.01;0.2;0.02;0.02;0.02];
            ub = [1.8;1.8;1.8;0.3;0.3;0.3;0.3;0.3];
        case 5
            lb = [0.01;0.01;0.01;0.01;0.01;0.2;0.02;0.02;0.02];
            ub = [1.8;1.8;1.8;0.3;0.3;0.3;0.3;0.3;0.3];
    end


    x0=phi;

   
    options = optimoptions('fmincon','SpecifyObjectiveGradient',true);
    options.MaxIterations = 1e2;
    phi = fmincon(@(phi)objective_func_phi_S(phi,L,U,V,Y,X,ite_main, s0, eta_mu, eta_s ,eta_w , Select{ite_main}, eta_y, N_vect),x0,A,b,Aeq,beq,lb,ub, [],options);



    for m=1:M
        [Dnew{m,1}, ~]=Gfunction(phi,1,m, U,V);
    end

    ite=ite+1;
    ite=ite+1;
    R=R+1;


    if R>3  
        for m=1:M
            Yresult{m,1}=Dnew{m,1}*X{m,ite_main};
        end
       
        break
    end
end
end
function [coeff,id]=OMPEnergyConstraint(coeff,id,percentage)
signCoeff=sign(coeff);
coeffId=[abs(coeff) id signCoeff];
coeffId=sortrows(coeffId,1,'descend');

coeffPower=coeff' * coeff;
coeffPowers=cumsum(coeffId(:,1).^2) / coeffPower;

coeff=coeffId(coeffPowers < percentage ,1) .* coeffId(coeffPowers < percentage , 3);
id=coeffId(coeffPowers < percentage ,2);




end
function obj = objectiveStep1(x,zHistory,Dnew,Select,L,rho,eta_w,eta_y,u,z,Y,L_tilda,eta_c,eta_x,counter);

x=reshape(x,size(Dnew,2),size(L_tilda,1));
sumf3=0;
for i=1:size(L_tilda,1)
    sumf3=sumf3+norm( (Select{i}*Y(:,i)) - Select{i} * Dnew * x(:,i) )^2;
end
obj=eta_w*sumf3 + eta_y*trace( (x')*(Dnew')*L*Dnew*x ) + eta_c*trace(x*L_tilda * (x'))+ rho/2*norm(x-reshape(z,size(x))+reshape(u,size(x)),'fro')^2 ;%+ eta_x*norm(z,1);


end
function xnew = xUpdater(Dnew,Select,L,rho,eta_w,eta_y,u,z,Y,L_tilda,eta_c,c_L_Tilda,A_L_Tilda)


A=eta_w * (Dnew') * (Select') * Select * Dnew + eta_y * (Dnew') * L * Dnew +rho/2*speye(size(Dnew,2));
B=rho * (u - z) - 2 * eta_w * (Dnew') * (Select') * Select * Y;



xnew=(2*A+2*A_L_Tilda*eta_c)\(-B-eta_c*c_L_Tilda);



end

function [znew,history] = zUpdater(alpha,M_bar,eta_x,x,u,rho)
P=rho*(M_bar')*M_bar;
q=eta_x * 1-rho*(x+u);
r=0;
[znew,history]=quadprog(P, q(:), r, 0, 1e8, rho, alpha);

znew=diag(M_bar).*znew;
end


function [z, history] = quadprog(P, q, r, lb, ub, rho, alpha)

t_start = tic;

%% Global constants and defaults

QUIET    = 1;
MAX_ITER = 1000;
ABSTOL   = 1e-4;
RELTOL   = 1e-2;

%% Data preprocessing

n = size(P,1);

%% ADMM solver

x = zeros(n,1);
z = zeros(n,1);
u = zeros(n,1);

if ~QUIET
    fprintf('%3s\t%10s\t%10s\t%10s\t%10s\t%10s\n', 'iter', ...
        'r norm', 'eps pri', 's norm', 'eps dual', 'objective');
end

for k = 1:MAX_ITER

    if k > 1
        x = R \ (R' \ (rho*(z - u) - q));
    else
        R = chol(P + rho*sparse(1:n,1:n,ones(1,n)));
        x = R \ (R' \ (rho*(z - u) - q));
    end

    % z-update with relaxation
    zold = z;
    x_hat = alpha*x +(1-alpha)*zold;
    z = min(ub, max(lb, x_hat + u));

    % u-update
    u = u + (x_hat - z);

    % diagnostics, reporting, termination checks
    history.objval(k)  =  objectiveStep1P2(P, q, r, x);

    history.r_norm(k)  = norm(x - z);
    history.s_norm(k)  = norm(-rho*(z - zold));

    history.eps_pri(k) = sqrt(n)*ABSTOL + RELTOL*max(norm(x), norm(-z));
    history.eps_dual(k)= sqrt(n)*ABSTOL + RELTOL*norm(rho*u);

    if ~QUIET
        fprintf('%3d\t%10.4f\t%10.4f\t%10.4f\t%10.4f\t%10.2f\n', k, ...
            history.r_norm(k), history.eps_pri(k), ...
            history.s_norm(k), history.eps_dual(k), history.objval(k));
    end

    if (history.r_norm(k) < history.eps_pri(k) && ...
            history.s_norm(k) < history.eps_dual(k))
        break;
    end
end

if ~QUIET
    toc(t_start);
end

end
function obj = objectiveStep1P2(P, q, r, x)
obj = 0.5*x'*P*x + q'*x + r;
end
function z = shrinkage(x, kappa)
z = max( 0, x - kappa ) - max( 0, -x - kappa );
end

function [f, g] = P1(Dnew,Select,L,rho,eta_w,eta_y,u,z,Y,L_tilda,eta_c,x)
f=f_P1(Dnew,Select,L,rho,eta_w,eta_y,u,z,Y,L_tilda,eta_c,x);

if nargout > 1 % gradient required
    g = gradP1(Dnew,Select,L,rho,eta_w,eta_y,u,z,Y,L_tilda,eta_c,x);
end

end

function f = f_P1(Dnew,Select,L,rho,eta_w,eta_y,u,z,Y,L_tilda,eta_c,x)
sumf3=0;
for i=1:size(L_tilda,1)
    sumf3=sumf3+norm( (Select{i}*Y(:,i)) - Select{i} * Dnew * x(:,i) )^2;
end
f=eta_w*sumf3 + eta_y*trace( (x')*(Dnew')*L*Dnew*x ) + eta_c*trace(x*L_tilda * (x'))+ rho/2*norm(x-z+u,'fro')^2;
end

function dLrho_dx = gradP1(Dnew,Select,L,rho,eta_w,eta_y,u,z,Y,L_tilda,eta_c,x)
df3_dx=sparse(zeros(size(Dnew,2),size(L_tilda,1)));
for i=1:size(L_tilda,1)
    A = -2*( (Select{i}*Y(:,i))' ) * Select{i} * Dnew ;
    B = (Select{i} * Dnew )' * (Select{i} * Dnew );
    df3_dx(:,i)= eta_w * (A' + (B' + B) * x(:,i)) ;
end

dLrho_dx = sparse(df3_dx + 2 * (eta_y * Dnew' * L * Dnew + rho/2 *eye(size(Dnew,2)))*x + 2*eta_c * (L_tilda * (x'))' +rho*(u-z));

end

