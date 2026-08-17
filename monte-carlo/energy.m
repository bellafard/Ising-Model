% energy.m -- total energy of a spin configuration (domain-wall count form)
% (c) Arash Bellafard, 2016. Part of ising-model-computational-physics.

function E = energy(sigma)

[row, col] = size(sigma);

E = 0; 
for i=1:row*col
    c(1) = mod(i-1,row)+1;
    c(2) = ceil(i/row);
    E = E + ( sigma(i)~=sigma(c(1), mod(c(2),col)+1) ) + ( sigma(i)~=sigma(mod(c(1),row)+1, c(2)) );
end
