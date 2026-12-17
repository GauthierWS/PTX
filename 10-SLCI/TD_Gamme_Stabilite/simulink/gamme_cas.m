function C = gamme_cas()
%GAMME_CAS  Les 12 boucles du TD "Gamme : stabilite par les marges".
%   Chaque cas : correcteur C(p) et systeme G(p) (polynomes en puissances
%   decroissantes de p), retard pur T (s), duree de simulation tf (s).
%   Retour unitaire. Le PD de G9 est impropre : il est traite a part
%   (gain + derivee) dans le modele Simulink.
C = struct('nom',{},'titre',{},'Cn',{},'Cd',{},'Gn',{},'Gd',{},'T',{},'tf',{},'PD',{});
pas = @(varargin) conv_all(varargin{:});

C(end+1) = cas('G1','P et premier ordre',            10,1,  1,[0.1 1],               0, 0.2);
C(end+1) = cas('G2','P et classe 1',                 10,1,  1,[0.1 1 0],             0, 2);
C(end+1) = cas('G3','P (Kp=4) et ordre 3 classe 0',   4,1,  5,pas([1 1],[0.1 1],[0.02 1]),   0, 3);
C(end+1) = cas('G4','P et ordre 3 classe 1',          4,1,  1,pas([0.5 1],[0.05 1],[1 0]),   0, 8);
C(end+1) = cas('G5','P et second ordre resonant',     5,1,  1,[0.01 0.04 1],         0, 3);
C(end+1) = cas('G6','PI et premier ordre',  [0.2 1],[0.2 0], 2,[0.5 1],              0, 3);
C(end+1) = cas('G7','PI bien place (Ti=1 s)',  2*[1 1],[1 0], 5,pas([1 1],[0.1 1],[0.02 1]),  0, 3);
C(end+1) = cas('G8','PI mal place (Ti=0,1 s)', 2*[0.1 1],[0.1 0], 5,pas([1 1],[0.1 1],[0.02 1]), 0, 4);
c9 = cas('G9','PD et classe 2',          10*[0.5 1],1, 1,pas([1 0 0],[0.02 1]),      0, 3);
c9.PD = [10 0.5];                                   % Kp et Td
C(end+1) = c9;
C(end+1) = cas('G10','P et ordre 3 classe 1 (K=50)', 50,1,  1,pas([0.1 1],[0.05 1],[1 0]),  0, 3);
C(end+1) = cas('G11','P, premier ordre et retard',    5,1,  1,[0.5 1],              0.1, 4);
C(end+1) = cas('G12','PI et classe 1 (Ti<tau)', [0.02 1],[0.02 0], 0.2,[0.1 1 0],   0, 6);
end

function s = cas(nom,titre,Cn,Cd,Gn,Gd,T,tf)
s = struct('nom',nom,'titre',titre,'Cn',Cn,'Cd',Cd,'Gn',Gn,'Gd',Gd,'T',T,'tf',tf,'PD',[]);
end

function p = conv_all(varargin)
p = 1;
for k = 1:numel(varargin), p = conv(p, varargin{k}); end
end
