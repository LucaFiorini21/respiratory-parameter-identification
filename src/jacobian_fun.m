function J = jacobian_fun(p, u, t)
% JACOBIAN_FUN  Matrice Jacobiana (sensibilita') dell'uscita del modello RLC
% a due parametri rispetto ai parametri p = [LC; RC].
%
%   J = jacobian_fun(p, u, t)
%
%   J e' una matrice N x 2 (N = numero di campioni):
%     J(:,j) = d y_pred / d p(j)
%   Poiche' l'errore e' e = y_pred - y_mis e y_mis non dipende da p, J e'
%   anche la Jacobiana dell'errore usata in Gauss-Newton (grad E = J'*e,
%   Hessiana ~ J'*J).
%
%   Le derivate sono approssimate con il rapporto incrementale (come visto
%   a lezione):
%     d y / d p(j) ~ [ y(p + dp_j) - y(p) ] / dp_j ,   dp_j = h*p(j)
%   con h = 1e-6: la perturbazione e' relativa al valore del parametro,
%   perche' LC (~1e-3) e RC (~1e-2) hanno ordini di grandezza diversi.
%
% Procedimento: simulo l'uscita nel punto p, poi per ogni parametro lo perturbo
% di una piccola quantita' relativa, risimulo e divido la differenza delle
% uscite per la perturbazione: ogni colonna di J e' una derivata parziale.

h = 1e-6;                              % perturbazione relativa

y_ref = rlc_fun_two_param(p, u, t);    % uscita nel punto di linearizzazione

n_p = numel(p);
J   = zeros(numel(y_ref), n_p);
for j = 1:n_p
    dp = h*abs(p(j));
    if dp == 0, dp = h; end            % parametro nullo: passo assoluto
    p_pert    = p;
    p_pert(j) = p_pert(j) + dp;        % perturbo solo il parametro j
    y_pert    = rlc_fun_two_param(p_pert, u, t);
    J(:,j)    = (y_pert - y_ref)/dp;
end
end
