function key = stats_legend(ax, handles, labels, location, sizePt)
% Keep the legend inside the frame with a short sample for each line.
key = legend(ax,handles,labels,'Location',location,'FontName','Arial', ...
    'FontSize',sizePt,'Box','on','LineWidth',0.5,'Color','w', ...
    'TextColor','#171717','EdgeColor','#262626','AutoUpdate','off');
if isprop(key,'IconColumnWidth')
    key.IconColumnWidth = 19;
end
end
