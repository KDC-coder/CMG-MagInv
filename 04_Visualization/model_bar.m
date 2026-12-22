function model_bar(fig,box,palette,ticks,label,fs)
%MODEL_BAR Draw a shared horizontal colour scale without resizing map axes.
box(2) = fig.Position(4)-box(2)-box(4);
ax = axes(fig,'Units','points','Position',box);
imagesc(ax,ticks([1 end]),[0 1],linspace(ticks(1),ticks(end),1024));
colormap(ax,palette);
set(ax,'XLim',ticks([1 end]),'XTick',ticks,'YTick',[], ...
    'FontSize',fs,'TickLength',[0.009 0.009],'Layer','top','Box','on', ...
    'XTickLabelRotation',0,'TickDir','out');
xlabel(ax,label,'FontSize',fs+0.5);
end
