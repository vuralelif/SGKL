%% Finding coefficients with lasso (alternating optimization part 1)
function [Xnew,avg_nnz]=lasso_g(Dnew,YY,m)
global ite_main eta_x eta_w Select


for i=1:size(YY{m,1},2)   
    eta_x_w=eta_x/eta_w;
    Xnew(:,i)=lasso_STU(Select{m,ite_main}*Dnew{m,1},Select{m,ite_main}*YY{m,1}(:,i),eta_x_w,1.0,1.2);
    n_nnz(i,:)=nnz(Xnew(:,i));
    eta_x_s(i)=eta_x_w;
   
    while(1)
        if n_nnz(i)<35
            eta_x_w=eta_x_w*0.8;
            Xnew(:,i)=lasso_STU(Select{m,ite_main}*Dnew{m,1},Select{m,ite_main}*YY{m,1}(:,i),eta_x_w,1.0,1.2);
            n_nnz(i,:)=nnz(Xnew(:,i));
        end
   
        if n_nnz(i)>45
            eta_x_w=eta_x_w/0.75;
            Xnew(:,i)=lasso_STU(Select{m,ite_main}*Dnew{m,1},Select{m,ite_main}*YY{m,1}(:,i),eta_x_w,1.0,1.2);
            n_nnz(i,:)=nnz(Xnew(:,i));
        end
        if n_nnz(i)>=35 && n_nnz(i)<=45
            eta_x_s(i)=eta_x_w;
            break;
        end
    end
end

avg_nnz=(sum(n_nnz))/size(YY{m,1},2);

end

function [z, history] = lasso_STU(A, b, lambda, rho, alpha)

t_start = tic;
%% Global constants and defaults
QUIET    = 0;
MAX_ITER = 1000;
ABSTOL   = 1e-4;
RELTOL   = 1e-2;

%Data preprocessing
[m, n] = size(A);

% save a matrix-vector multiply
Atb = A'*b;
%ADMM solver
x = zeros(n,1);
z = zeros(n,1);
u = zeros(n,1);

% cache the factorization
[L U] = factor(A, rho);

if ~QUIET
end

for k = 1:MAX_ITER

    % x-update
    q = Atb + rho*(z - u);    % temporary value
    if( m >= n )    % if skinny
       x = U \ (L \ q);
    else            % if fat
       x = q/rho - (A'*(U \ ( L \ (A*q) )))/rho^2;
    end

    % z-update with relaxation
    zold = z;
    x_hat = alpha*x + (1 - alpha)*zold;
    z = shrinkage(x_hat + u, lambda/rho);

    % u-update
    u = u + (x_hat - z);

    % diagnostics, reporting, termination checks
    history.objval(k)  = objective(A, b, lambda, x, z);

    history.r_norm(k)  = norm(x - z);
    history.s_norm(k)  = norm(-rho*(z - zold));

    history.eps_pri(k) = sqrt(n)*ABSTOL + RELTOL*max(norm(x), norm(-z));
    history.eps_dual(k)= sqrt(n)*ABSTOL + RELTOL*norm(rho*u);


    if (history.r_norm(k) < history.eps_pri(k) && ...
       history.s_norm(k) < history.eps_dual(k))
         break;
    end

end


end

function p = objective(A, b, lambda, x, z)
    p = ( sum((A*x-b ).^2) + lambda*norm(z,1) );
end

function z = shrinkage(x, kappa)
    z = max( 0, x - kappa ) - max( 0, -x - kappa );
end

function [L U] = factor(A, rho)
    [m, n] = size(A);
    if ( m >= n )    % if skinny
       L = chol( A'*A + rho*speye(n), 'lower' );
    else            % if fat
       L = chol( speye(m) + 1/rho*(A*A'), 'lower' );
    end

    % force matlab to recognize the upper / lower triangular structure
    L = sparse(L);
    U = sparse(L');
end