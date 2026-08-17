% plotspins.m -- render a spin configuration as an image
% (c) Arash Bellafard, 2016. Part of ising-model-computational-physics.

function plotspins(sigma, title1)

if nargin<2
    title1 = '';
elseif (~ischar(title1))
    error('Second argument must be a string!');
end

[row, col] = size(sigma);
plot_title = sprintf('%dx%d Ising model',row,col);

image((sigma+1)*128);

title(plot_title)
xlabel(title1,'Color','k')
set(gca,'YTickLabel',[],'XTickLabel',[],'XTick',[],'YTick',[]); 
axis square; colormap bone; drawnow;

