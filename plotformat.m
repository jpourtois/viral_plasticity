%% Date: 09/02/2026
%% Author: Tapan Goel, modified 

% This function takes a single axis handle for a line/scatter plot and
% formats the ticks, tick labels, axis labels, legend etc

function ax = plotformat(ax)

    %% Create and format legend
    lgd = legend(ax); 
    lgd.FontSize = 12;
    lgd.Box = 'off';
    lgd.Location = 'best';
    lgd.Interpreter = 'latex';

    %% Format ticks
    ax.LineWidth = 1.5;
    ax.FontSize = 12;
    ax.TickLabelInterpreter = 'latex';
    ax.YLim(2) = 1.05*ax.YLim(2);
    
    %% Format box
    ax.Box = 'off';

    %% Format axis labels
    ax.XLabel.Interpreter = 'latex';
    ax.YLabel.Interpreter = 'latex';
    ax.XLabel.FontSize = 14;
    ax.YLabel.FontSize = 14;
    
end
