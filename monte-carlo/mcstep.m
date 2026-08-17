% mcstep.m -- one vectorized checkerboard Metropolis sweep (returns updated spins, M, E)
% (c) Arash Bellafard, 2016. Part of ising-model-computational-physics.

function [sigma, M, E] = mcstep(sigma,beta,E)

[row, col] = size(sigma);
U = rand(length(sigma));

for choice = 0:1
    neighbors = circshift(sigma, [0 1])  + circshift(sigma, [0 -1]) + circshift(sigma, [1 0])  + circshift(sigma, [-1 0]); 

    DeltaE = sigma .* neighbors;
    
    p = exp(-beta*DeltaE);

    transitions = (U < p) .* (rand(row,col) < 0.5) .* (circshift(repmat(eye(2),ceil(row/2),ceil(col/2)),[0 choice]))* -2+1;

    Echange = sum(sum((U < p) .* (rand(row,col) < 0.5) .* (circshift(repmat(eye(2),ceil(row/2),ceil(col/2)),[0 choice])) .* DeltaE));
    E = E + Echange;

    sigma = sigma .* transitions; 
end

M = sum(sum(sigma)); 
%E = energy(sigma); 

end

