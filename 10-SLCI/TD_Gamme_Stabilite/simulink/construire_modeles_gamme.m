%CONSTRUIRE_MODELES_GAMME  Cree les 12 modeles Simulink G1.slx ... G12.slx
%   (consigne en echelon, comparateur, correcteur, systeme, retour unitaire,
%   oscilloscope et enregistrement de s(t) dans l'espace de travail).
%   A lancer depuis ce dossier :  >> construire_modeles_gamme
%   Necessite Simulink. Les modeles existants sont ecrases.
clear; cas = gamme_cas();
for k = 1:numel(cas)
    c = cas(k); mdl = c.nom;
    if bdIsLoaded(mdl), close_system(mdl, 0); end
    if exist([mdl '.slx'], 'file'), delete([mdl '.slx']); end
    new_system(mdl); open_system(mdl);
    set_param(mdl, 'StopTime', num2str(c.tf), 'Solver', 'ode45', 'MaxStep', num2str(c.tf/2000), ...
        'Description', sprintf('TD Gamme stabilite - %s : %s', c.nom, c.titre));

    y = 100;                                          % ordonnee de la chaine directe
    add_block('simulink/Sources/Step', [mdl '/Consigne'], 'Time', '0', 'Before', '0', 'After', '1', ...
        'Position', [30 y-15 60 y+15]);
    add_block('simulink/Math Operations/Sum', [mdl '/Comparateur'], 'Inputs', '|+-', 'IconShape', 'round', ...
        'Position', [110 y-12 134 y+12]);
    % --- correcteur
    if isempty(c.PD)
        add_block('simulink/Continuous/Transfer Fcn', [mdl '/Correcteur C(p)'], ...
            'Numerator', mat2str(c.Cn), 'Denominator', mat2str(c.Cd), 'Position', [180 y-25 290 y+25]);
        sortieC = 'Correcteur C(p)/1'; entreeC = 'Correcteur C(p)/1';
    else   % PD impropre : Kp*(e + Td*de/dt)
        Kp = c.PD(1); Td = c.PD(2);
        add_block('simulink/Continuous/Derivative', [mdl '/Derivee'], 'Position', [180 y+30 220 y+60]);
        add_block('simulink/Math Operations/Gain', [mdl '/Td'], 'Gain', num2str(Td), 'Position', [240 y+30 270 y+60]);
        add_block('simulink/Math Operations/Sum', [mdl '/Somme PD'], 'Inputs', '++', 'Position', [300 y-12 320 y+12]);
        add_block('simulink/Math Operations/Gain', [mdl '/Kp'], 'Gain', num2str(Kp), 'Position', [340 y-15 370 y+15]);
        add_line(mdl, 'Comparateur/1', 'Somme PD/1', 'autorouting', 'on');
        add_line(mdl, 'Comparateur/1', 'Derivee/1', 'autorouting', 'on');
        add_line(mdl, 'Derivee/1', 'Td/1'); add_line(mdl, 'Td/1', 'Somme PD/2', 'autorouting', 'on');
        add_line(mdl, 'Somme PD/1', 'Kp/1');
        sortieC = 'Kp/1'; entreeC = '';
    end
    x0 = 400;
    % --- systeme (et retard eventuel)
    add_block('simulink/Continuous/Transfer Fcn', [mdl '/Systeme G(p)'], ...
        'Numerator', mat2str(c.Gn), 'Denominator', mat2str(c.Gd), 'Position', [x0 y-25 x0+150 y+25]);
    sortieG = 'Systeme G(p)/1'; xs = x0+190;
    if c.T > 0
        add_block('simulink/Continuous/Transport Delay', [mdl '/Retard'], 'DelayTime', num2str(c.T), ...
            'Position', [xs y-15 xs+50 y+15]);
        add_line(mdl, 'Systeme G(p)/1', 'Retard/1'); sortieG = 'Retard/1'; xs = xs+90;
    end
    add_block('simulink/Sinks/Scope', [mdl '/s(t)'], 'Position', [xs+60 y-15 xs+90 y+15]);
    add_block('simulink/Sinks/To Workspace', [mdl '/Vers espace de travail'], 'VariableName', ['s_' mdl], ...
        'SaveFormat', 'Timeseries', 'Position', [xs+40 y+40 xs+130 y+64]);

    % --- liaisons
    add_line(mdl, 'Consigne/1', 'Comparateur/1');
    if ~isempty(entreeC), add_line(mdl, 'Comparateur/1', entreeC); end
    add_line(mdl, sortieC, 'Systeme G(p)/1', 'autorouting', 'on');
    add_line(mdl, sortieG, 's(t)/1', 'autorouting', 'on');
    add_line(mdl, sortieG, 'Vers espace de travail/1', 'autorouting', 'on');
    add_line(mdl, sortieG, 'Comparateur/2', 'autorouting', 'on');   % retour unitaire

    save_system(mdl); close_system(mdl);
    fprintf('%s.slx cree (%s)\n', mdl, c.titre);
end
