function cmg_export(fig,outputDir,number)
% Write a white background and retain vector text and lines in the PDF.
filename = fullfile(outputDir,sprintf('Figure_%02d.pdf',number));
cleanup = onCleanup(@() close(fig));
drawnow;
exportgraphics(fig,filename,'ContentType','vector','BackgroundColor','white', ...
    'Units','points','Padding',8);
fprintf('Saved %s\n',filename);
end
