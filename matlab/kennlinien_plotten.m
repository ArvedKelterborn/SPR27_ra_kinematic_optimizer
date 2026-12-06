% Raderhebungskurven aus den Adams-Exporten plotten und als PDF nach plots speichern
% Jede CSV-Datei enthält die Spalten hub, sturz, spur, wz_z
% Je Datensatz eine feste Farbe: Vorderachse blau, Hinterachse alt orange, SPR27 grün, optimiert violett

dateien = {'ha_alt.csv', 'ha_spr27.csv', 'ha_opt.csv'};
namen   = {'Rear axle (current)', 'Rear axle (SPR27)', 'Rear axle (optimized)'};
farben  = [0.850 0.325 0.098;
           0.466 0.674 0.188;
           0.494 0.184 0.556];
praefix = 'rear_';    % für die Vorderachse 'front_'

groessen = {'sturz', 'Camber angle in deg',        'camber';
            'spur',  'Toe angle in deg',           'toe';
            'wz_z',  'Roll center height in mm',   'roll_center_height'};

if ~exist('plots', 'dir')
    mkdir('plots');
end

for g = 1:size(groessen, 1)
    fig = figure('Units', 'centimeters', 'Position', [2 2 16 9]);
    hold on
    for k = 1:numel(dateien)
        T = readtable(dateien{k});
        plot(T.hub, T.(groessen{g, 1}), 'LineWidth', 1.5, 'Color', farben(k, :));
    end
    hold off
    grid on
    box on
    xlim([-30 30]);
    xlabel('Wheel travel in mm');
    ylabel(groessen{g, 2});
    set(gca, 'FontSize', 11);
    if numel(dateien) > 1
        legend(namen, 'Location', 'best');
    end
    exportgraphics(fig, fullfile('plots', [praefix 'curve_' groessen{g, 3} '.pdf']), 'ContentType', 'vector');
end
