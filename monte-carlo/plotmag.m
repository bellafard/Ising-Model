% plotmag.m -- plot magnetization history
% (c) Arash Bellafard, 2016. Part of ising-model-computational-physics.

clear; clc;

N = 32;
stps = 1000;

for t = 1:100
    T = 0.01 * t;
    beta = 1/T;
    sigma=(-1).^(round(rand(N))); 
    E = energy(sigma);
    % sigma = ones(N); E = 0;

    for i=1:stps
        [sigma, M, E] = mcstep(sigma,beta,E);
    end
    
    res.temp(t) = T;
    res.mag(t) = M;
    res.energy(t) = E;
end

plot(res.temp,res.mag);


