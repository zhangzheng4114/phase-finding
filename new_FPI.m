function [phi, err, iter, runtime] = new_FPI(coef, parity)
%--------------------------------------------------------------------------
%Improved FPI method for finding phase factors. 
%This algorithm is improved based on the QSP_CM algorithm in QSPPACK(https://github.com/qsppack/QSPPACK/blob/master/Solvers/Optimization/QSP_CM.m).

% Input:
%           coef --- Chebyshev coefficients
%         parity --- Parity of phi (0 -- even, 1 -- odd)

%
% Output:
%       phi --- reduced phase factors
%                 
tic

%--------------------------------------------------------------------------
% opts.criteria = 1e-15*d;
maxiter = 1e5;
crit = 1e-12;
pri = 1;
itprint = 0;   

%--------------------------------------------------------------------------
%  setup print format

stra1 = ['%4s','%13s','\n'];
str_head = sprintf(stra1,'iter','err');
str_num = '%4d  %+5.4e \n';


phi = coef/2;
iter = 0;

%--------------------------------------------------------------------------

while true
    phi_full = r2f(phi,parity,false);
    Fval = imag(getP(phi_full))';
    res = Fval - coef;
    err = norm(res, 1);
    iter = iter + 1;
    if iter>=maxiter; fprintf("Max iteration reached.\n"); break; end
    if err<crit; fprintf("Stop criteria satisfied.\n"); break; end
    phi = phi - res/2;
    if(pri&&mod(iter,itprint)==0)
        if(iter==1||mod(iter-itprint,itprint*10)==0)
            fprintf("%s",str_head);
        end
        fprintf(str_num,iter,err);
    end
end

runtime = toc;
end
