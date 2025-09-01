function [Vmin,output]= Wmincon_SS(cmesh, v0, m0, Scheme, errReg, errIrreg, solver, sigma)
% Wmincon - find a constrained Willmore minimizer using subdivision method
%  Usage
%    [Vmin]= Wmincon_SS(cmesh, v0, m0, Scheme, errReg, errIrreg, solver);
%  Inputs
%    cmesh       control mesh of a subdivision surface
%    v0          reduced volume
%                v0 = 1: round sphere
%                v0 = 0: connected double sphere
%    m0          reduced total mean curvature/4/pi
%    Scheme      approximation scheme
%                   'Loop', 'C2g0' (subdivision methods)
%    errReg      tolerance of the error of W, default:
%    errIrreg      errReg = 10^-8; errIrreg = 10^-8;
%    solver      optimization solver: 'granso' or 'fmincon'
%  Outputs
%    Vmin        computed minimizer
%
%  Example:
%      cmesh = MakeTetrahedron(3);
%      cmesh{1} = normr(cmesh{1});
%      [Vmin]=Wmincon_SS(cmesh, 0.8, 1, 'Loop', 10^-8, 10^-8);
%

if nargin==4
    errReg = 10^-8; errIrreg = 10^-8;
end

% Compute the area of the initial mesh. We will constrain the W-minimizer
% to have the same area.
mesh = Precompute_SS(cmesh, Scheme, errReg, errIrreg);

[W0, A0, ~, ~, ~, ~, ~, ~] = WAVM_SS(mesh);

if ~isempty(v0)
    V0 =4*pi/3*(A0/4/pi)^1.5*v0;
end
if ~isempty(m0)
    M0 = 4*pi*m0*(A0/4/pi)^.5;
end

FixInds=[];

% Shape input mesh into a vector
start=cmesh{1};
start=start(:);
start(FixInds)=[];

%% Set other minimization constraints

%% Values to avoid repeated computation
myW=[]; mygradW=[];
myA=[]; mygradA=[]; 
myV=[]; mygradV=[]; 
myM=[]; mygradM=[];

changeLast=[];
WLast = W0;
dimension=size(cmesh{1});
changeJar{1,1}='change';
changeJar{2,1}='Willmore';

jarCounter=0;
objCounter=0;
conCounter=0;
compCounter=0;

%% The two grid approach is not incorportated here yet.
% errCounter=1;
% errSizeCounter=1;
% Relative error between the W-values of the coarse grid (mesh) and fine grid (fmesh)
% errRel = zeros(1000*errSizeCounter,1);

ADAPTIVE = false;

%% Compute objective and constraints
    function [W,gradW] = objFun(change)
        change=reshape(change,dimension);
        if ~isequal(change,changeLast)% Check if computation is necessary
            objCounter=objCounter+1;
            mesh{1,1} = change;
            [myW, myA, myV, myM, mygradW, mygradA, mygradV, mygradM] = WAVM_SS(mesh);
            
            if ADAPTIVE
                % if W is reasonbly small, then calculate the relative error
                % and see if it is necessary to recompute the basis functions
                % on a different grid
                if myW < 100
                    % if a significant change in W, then recompute basis
                    if compCounter < 20
                        if abs(WLast-myW)>WLast/3
                            cmesh{1} = mesh{1,1};
                            mesh = Precompute_SS(cmesh, Scheme, errReg, errIrreg);
                            change = mesh{1,1};
                            compCounter = compCounter + 1;
                        end
                    end
                end
            end
            %
            changeLast = change;
            WLast = myW;
        end
        W=myW;
        gradW=mygradW(:);
        if exist('sigma','var')
            [E,dE] = HE_SS(mesh);
            W=W+sigma*E;
            gradW=gradW+sigma*dE(:);
        end
        if strcmp(solver,'snopt'), gradW = gradW'; end
    end

    function [ceq,ceq_grad] = constFun(change)
        change=reshape(change,dimension);
        if ~isequal(change,changeLast)% Check if computation is necessary
            conCounter = conCounter+1;
            mesh{1,1} = change;
            % fmesh{1,1} = change;
            [myW, myA, myV, myM, mygradW, mygradA, mygradV, mygradM] = WAVM_SS(mesh);
            
            if ADAPTIVE
                % if W is reasonbly small, then calculate the relative error
                % and see if recompute the basis is necessary
                if myW < 100
                    % if a significant change in W, then recompute basis
                    if compCounter < 20
                        if abs(WLast-myW)>WLast/3
                            cmesh{1} = mesh{1,1};
                            mesh = Precompute_SS(cmesh, Scheme, errReg, errIrreg);
                            change = mesh{1,1};
                            compCounter = compCounter + 1;
                        end
                    end
                    WLast = myW;
                end
            end
            %
            changeLast = change;
        end
        % Now compute constraint functions
        ceq(1) = myA-A0;
        ceq_grad = mygradA(:);
        if exist('V0','var'), ceq(2) = myV-V0; ceq_grad=[ceq_grad,mygradV(:)]; end
        if exist('M0','var'), ceq(3) = myM-M0; ceq_grad=[ceq_grad,mygradM(:)]; end
        ceq = ceq';
        if strcmp(solver,'snopt'), ceq_grad = ceq_grad'; end
    end

    function [c,ceq,gradc,gradceq] = constFun_fmincon(change)
        [ceq,gradceq] = constFun(change);
        c=[]; gradc=[];
    end

%% save data function (output function)
    function stop = outputfun_fmincon(change,optimValues,state)
        if strcmp(state,'iter')
            change=reshape(change,dimension);
            jarCounter=jarCounter+1;
            if(mod(jarCounter,20)==0)
                changeJar{1,ceil(jarCounter/20)+1}=change;
                changeJar{2,ceil(jarCounter/20)+1}=optimValues.fval;
                save changeJar changeJar;
            end
            stop=false;
        else
            stop=false;
        end
    end

    function halt = outputfun_granso( iter, change, penaltyfn_parts, d, ...
            get_BFGS_state_fn, H_regularized, ...
            ls_evals, alpha, ...
            n_gradients, stat_vec, stat_val, ...
            fallback_level)
        change=reshape(change,dimension);
        jarCounter=jarCounter+1;
        if(mod(jarCounter,50)==0)
            changeJar{1,ceil(jarCounter/50)+1}=change;
            changeJar{2,ceil(jarCounter/50)+1}=penaltyfn_parts.f;
            save changeJar changeJar;
        end
        halt=false;
    end

if ~exist('solver','var'), solver = 'fmincon'; end
if strcmp(solver,'granso')
    opts.print_ascii=true;
    % Define GRANSO options
    opts.opt_tol = 10^-8;
    opts.x0 = start;
    opts.maxit = 10000;
    opts.halt_log_fn = @outputfun_granso;
    nvars = length(start);
    % Run Minimizations
    soln = granso(nvars,@objFun,[],@constFun,opts);
    output = soln;
    % Reshape the output into an array
    Vmin = reshape(soln.final.x,dimension);
elseif strcmp(solver,'snopt')
    snscreen on;
    % snprint('Wmincon_SS_SNOPT.out');
    snspec('Wmincon_SS_SNOPT.spc');
    %
    [change,W,~,~] = snsolve(@objFun,start,[],[],[],[],[],[],@constFun_fmincon);
    Vmin = reshape(change,dimension);
    output.fval = W;
    snscreen off
elseif strcmp(solver,'fmincon')
    % define fmincon options
    opts.Display='iter';
    opts.OutputFcn=@outputfun_fmincon;
    % Max functions evaluations and tolerance
    opts.MaxFunEvals=10^5;
    opts.MaxIter=10^5;
    opts.TolFun=10^-7;
    opts.TolX=10^-8;
    % Gradient and algorithm choice
    opts.GradObj='on';
    opts.GradConstr='on';
    opts.DerivativeCheck='off';
    opts.Algorithm='SQP';
    [change,W,exitflag,output,lambda,gradW]= fmincon(@objFun,start,[],[],[],[],[],[],@constFun_fmincon,opts);
    Vmin = reshape(change,dimension);
    output.fval = W;
end
end
% 
% Copyright (c) 2013-2017 Jingmin Chen, Andrew Zigerelli, Patrick Brogan, Yilin Yang and Thomas Yu
%