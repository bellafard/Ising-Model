% ising.m -- driver: evolve an NxN 2D Ising model at inverse temperature beta
% (c) Arash Bellafard, 2016. Part of ising-model-computational-physics.

%% Input variables
N    = 8; % must be even
beta = log(1+sqrt(2));
stps = 1000;

%% Evolve the system
sigma=(-1).^(round(rand(N))); 
E = energy(sigma);
% sigma = ones(N); E = 0;

for i=1:stps
    [sigma, M, E] = mcstep(sigma,beta,E);

    title = sprintf('beta = %0.2f, M = %0.2f, E = %0.2f, i = %d', beta, M/N^2, E/N^2,i); 
    plotspins(sigma,title);
end

sprintf('beta = %0.2f, M = %0.2f, E = %0.2f', beta, M/N^2, E/N^2);


