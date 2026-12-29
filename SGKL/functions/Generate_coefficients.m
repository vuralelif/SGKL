function XX=Generate_coefficients(numofsample,m,sparsity,N,subdic)

num_Xdata=1;
XX=[];
while 1
    X=gen_sparseX(N(m),10,subdic,sparsity,num_Xdata);
    XX=[XX X];
    num_Xdata= num_Xdata+1;
    if  num_Xdata>numofsample
        break
    end
end

function X=gen_sparseX(N,data_point,subdic,sparsity,num_Xdata)


exp=exp_dst(10);
%% Choose 4 random values from Exp distribution(#subdictionary=4) 
r=round(rand*data_point+1);
for i=1:subdic-1;
    b=round(rand*data_point+1);
    L=ismember(r,b);
    cond=sum(L);
    while cond
        b=round(rand*data_point+1);
        L=ismember(r,b);
        cond=sum(L);
    end
    r=[r b];
end

%% Normalize randomly chosen values from exponential distribution
r=sort(r);
expd=exp(r);
sumexp=sum(expd);
nor_exp=expd./sumexp;

%% After normalization multiply normalized values with sparsity(sparsity=#nonzero entry)
sp_exp=nor_exp*sparsity;
sp_exp=round(sp_exp);
s1=sum(sp_exp);
if s1>sparsity % to satisfy sparsity 10,15,20,25,30
    sp_exp(1,subdic)= sp_exp(1,subdic)-1;
    if  sp_exp(1,subdic)==-1
        sp_exp(1,subdic)=0;
        sp_exp(1,subdic-1)= sp_exp(1,subdic-1)-1;
    end
end
if s1<sparsity
    sp_exp(1,1)= sp_exp(1,1)+1;
end

%% Selecting random place for nonzero entries for each X vector
for i=1:subdic
    c=sp_exp(1,i);
    x1=rand*(N-1)+1; % generating a number between (1,100)
    x1=sort(round(x1));
    if c==0;
        x1=0;
    else
        for j=1:c-1
            x2=round(rand*(N-1)+1); % generating a number between (1,100)
            L=ismember(x1,x2);
            cond=sum(L);
            while cond
                x2=round(rand*(N-1)+1);
                L=ismember(x1,x2);
                cond=sum(L);
            end
            x1=[x1;x2];
            x1=sort(x1);
        end
        
    end
    x_place{i,:}=x1;
end

    

X=[];
dic_number=1;
while 1
     j=sp_exp(1,dic_number);
     X1=zeros(N,1); 
    for k=1:j
        a=x_place{dic_number,1}(k,1);
        X1(a,1)=lap_rnd;  %laplacedist
    end
    X=[X;X1];
    dic_number=dic_number+1;
    if dic_number>subdic
           break
    end
end

function exp=exp_dst(data_point)
%% Exponential dist with random scale 
s=rand*5+1; % generating random 'mu' between [1,6]
mu=round(s);
mu(mu>data_point)=data_point;
exp=exppdf(0:data_point,mu);


function fx=lap_rnd
%distribution parameters estimation  y=(1/(2*b))*exp(-(abs(x-mu))/b); mu=0,b=1
mu = 0; %mean(x);                                                   
sigma =sqrt(2); % std(x);                                                 
xprim = mu + linspace(-sigma/10, sigma/10, 100); % xprim vector generation [-3*sigma+mu 3*sigma+mu]

% xprim=(rand(1,1)-0.5)*3;
fx1 =4*(1/sqrt(2*(sigma^2))*exp(-sqrt(2/(sigma^2))*abs(xprim-mu))); % calculate the Laplace PDF
random=round(rand*99+1);
fx=fx1(random);
