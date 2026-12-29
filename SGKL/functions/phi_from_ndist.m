%% Generating phi from Normal Distribution with specified mean and variance

function phi=phi_from_ndist
subdic=4;
delta_m_sq=0.6;
mu = delta_m_sq*randn(1e2,1);
mu( abs(mu) > 1 ) = [];
mu = abs( mu );
mu = sort(mu(1:subdic));


s0=0.25;
delta_s_sq=0.05;

sigma = s0+delta_s_sq*randn(1e2,1);
sigma( sigma < 0.1 ) = [];
sigma=sigma(1:subdic);


phi=[mu;sigma];