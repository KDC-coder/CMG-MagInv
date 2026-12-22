function ax = model_map(fig,box,x,y,C,limits,xt,yt,xlab,ylab,depth,fs)
%MODEL_MAP Map a matrix to cell centres and draw inactive cells in grey.
% box gives the left and top margins, width and height in points.
p = box;
p(2) = fig.Position(4)-box(2)-box(4);
ax = axes(fig,'Units','points','Position',p);
im = imagesc(ax,x([1 end]),y([1 end]),C,limits);
if any(~isfinite(C),'all')
    im.AlphaData = double(isfinite(C));
end
colormap(ax,parula(256));
if depth
    ax.YDir = 'reverse';
else
    ax.YDir = 'normal';
end
set(ax,'Color',[220 220 220]/255,'FontSize',fs,'Layer','top', ...
    'TickLength',[0.014 0.014],'XTick',xt,'YTick',yt,'Box','on', ...
    'XTickLabelRotation',0,'YTickLabelRotation',0);
ax.YAxis.Exponent = 0;
xlabel(ax,xlab);
ylabel(ax,ylab);
hold(ax,'on');
end
