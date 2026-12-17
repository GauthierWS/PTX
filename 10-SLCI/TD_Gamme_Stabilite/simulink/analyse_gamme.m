%ANALYSE_GAMME  Verifie les valeurs du corrige pour les 12 boucles :
%   Bode de la FTBO avec marges (margin), Black (nichols + grille), et
%   reponse indicielle simulee dans Simulink (modeles de construire_modeles_gamme).
%   Necessite la Control System Toolbox (et Simulink pour la partie temporelle).
%   Usage :  >> analyse_gamme          (tous les cas)
%            >> numeros = [5 7]; analyse_gamme   (quelques cas)
cas = gamme_cas();
if ~exist('numeros', 'var'), numeros = 1:numel(cas); end
fprintf('%-4s %8s %8s %8s %8s %8s\n', 'cas', 'wc0', 'Mphi', 'w-180', 'MG(dB)', 'stable');
for k = numeros
    c = cas(k);
    H = tf(c.Cn, c.Cd) * tf(c.Gn, c.Gd);
    H.InputDelay = c.T;
    [Gm, Pm, Wcg, Wcp] = margin(H);
    st = isstable(feedback(minreal(pade(H, 6)), 1));
    fprintf('%-4s %8.3g %8.3g %8.3g %8.3g %8d\n', c.nom, Wcp, Pm, Wcg, 20*log10(Gm), st);

    figure('Name', [c.nom ' - ' c.titre], 'NumberTitle', 'off');
    subplot(2, 2, [1 3]); margin(H); grid on; title(sprintf('%s : Bode de la FTBO', c.nom));
    subplot(2, 2, 2); nichols(H); ngrid; title('Black');
    subplot(2, 2, 4);
    if exist([c.nom '.slx'], 'file')
        out = sim(c.nom, 'ReturnWorkspaceOutputs', 'on');
        s = out.get(['s_' c.nom]);
        plot(s.Time, s.Data, 'LineWidth', 1.5); grid on;
        title('Reponse indicielle BF (Simulink)');
    else
        step(feedback(H, 1), c.tf); grid on; title('Reponse indicielle BF (step)');
    end
    xlabel('t (s)'); ylabel('s(t)');
end
