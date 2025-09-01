function [Vmin,output]= Wmincon_SS(cmesh, v0, m0, Scheme, errReg, errIrreg,solver)
% Wmincon - find a constrained Willmore minimizer using subdivision method
%  Usage
%    [Vmin,lambda,output]= Wmincon_SS(cmesh, v0, m0, Scheme);
%  Inputs
%    cmesh       control mesh of a subdivision surface
%    v0          reduced volume
%                v0 = 1: round sphere
%                v0 = 0: connected double sphere
%    m0          reduced total mean curvature/4/pi
%    Scheme      approximation scheme
%                   'Loop', 'C2g0' (subdivision methods)
%    errReg  tolerance of the error of W
%    errIrreg
%    solver      optimization solver: 'granso' or 'fmincon'
%  Outputs
%    Vmin        computed minimizer
%    lambda      Lagrange multipliers
%
%  Usage
%    Example:
%      cmesh = MakeTetrahedron(3);
%      cmesh{1} = normr(cmesh{1});
%      [Vmin,lambda]=Wmincon_SS(cmesh, 0.8, 1, 'Loop', 10^-8, 10^-8);
%

% Compute the area of the initial mesh. We will constrain the W-minimizer
% to have the same area.
mesh = Precompute_SS(cmesh, Scheme, errReg, errIrreg);

[W0, A0, ~, ~, ~, ~, ~, ~] = WAVM_Pinned(mesh);

if ~isempty(v0),
    V0 =4*pi/3*(A0/4/pi)^1.5*v0;
end
if ~isempty(m0),
    M0 = 4*pi*m0*(A0/4/pi)^.5;
end

% Shape input mesh into a vector
start=cmesh{1};
start=start(:);

%% Set other minimization constraints

%% Values to avoid repeated computation
myW=[]; mygradW=[];
myA=[]; mygradA=[]; 
myV=[]; mygradV=[]; 
myM=[]; mygradM=[];

changeLast=[];
WLast = W0;
PRECOMPUTED_DATA_CHANGED = 0;
dimension=size(cmesh{1});
changeJar{1,1}='change';
changeJar{2,1}='Willmore';

jarCounter=0;
objCounter=0;
conCounter=0;
compCounter=0;
errCounter=1;
errSizeCounter=1;
% Relative error between the W-values of the coarse grid (mesh) and fine grid (fmesh)
errRel = zeros(1000*errSizeCounter,1);

%% Compute objective and constraints
    function [W,gradW] = objFun(change)
        change=reshape(change,dimension);
        if ~isequal(change,changeLast)% Check if computation is necessary
            objCounter=objCounter+1;
            mesh{1,1} = change;
            fmesh{1,1} = change;
            if (PRECOMPUTED_DATA_CHANGED) 
              [myW, myA, myV, myM, mygradW, mygradA, mygradV, mygradM] = WAVM_Pinned(mesh,1);
              PRECOMPUTED_DATA_CHANGED = 0;
            else
              [myW, myA, myV, myM, mygradW, mygradA, mygradV, mygradM] = WAVM_Pinned(mesh);
            end

            
            % if W is reasonbly small, then calculate the relative error
            % and see if recompute the basis is necessary
            if myW < 100
                % if a significant change in W, then recompute basis
                if compCounter < 20
                    if abs(WLast-myW)>WLast/3
                        cmesh{1} = mesh{1,1};
                        mesh = Precompute_SS(cmesh, Scheme, errReg, errIrreg);
                        PRECOMPUTED_DATA_CHANGED = 1;
                        change = mesh{1,1};
                        compCounter = compCounter + 1;
                    end
                end
            end
            changeLast = change;
            WLast = myW;
        end
        W=myW;
        gradW=mygradW(:);
    end

    function [ceq,ceq_grad] = constFun(change)
        change=reshape(change,dimension);
        if ~isequal(change,changeLast)% Check if computation is necessary
            conCounter = conCounter+1;
            mesh{1,1} = change;
            fmesh{1,1} = change;
            
            if (PRECOMPUTED_DATA_CHANGED) 
              [myW, myA, myV, myM, mygradW, mygradA, mygradV, mygradM] = WAVM_Pinned(mesh,1);
              PRECOMPUTED_DATA_CHANGED = 0;
            else
              [myW, myA, myV, myM, mygradW, mygradA, mygradV, mygradM] = WAVM_Pinned(mesh);
            end
            
            % if W is reasonbly small, then calculate the relative error
            % and see if recompute the basis is necessary
            if myW < 100
                % if a significant change in W, then recompute basis
                if compCounter < 20
                    if abs(WLast-myW)>WLast/3
                        cmesh{1} = mesh{1,1};
                        mesh = Precompute_SS(cmesh, Scheme, errReg, errIrreg);
                        PRECOMPUTED_DATA_CHANGED = 1;
                        change = mesh{1,1};
                        compCounter = compCounter + 1;
                    end
                end
                WLast = myW;
            end
            changeLast = change;
        end
        % Now compute constraint functions
        ceq(1) = myA-A0;
        ceq_grad = mygradA(:);
        if exist('V0','var'), ceq(2) = myV-V0; ceq_grad=[ceq_grad,mygradV(:)]; end
        if exist('M0','var'), ceq(3) = myM-M0; ceq_grad=[ceq_grad,mygradM(:)]; end
        ceq = ceq';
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

if ~exist('solver','var'), solver = 'granso'; end
if strcmp(solver,'granso')
    % Define GRANSO options
    opts.x0 = start;
    opts.maxit = 10000;
    opts.halt_log_fn = @outputfun_granso;
    nvars = length(start);
    % Run Minimizations
    soln = granso(nvars,@objFun,[],@constFun,opts);
    output = soln;
    % Reshape the output into an array
    Vmin = reshape(soln.final.x,dimension);
elseif strcmp(solver,'fmincon')
    % define fmincon options
    opts.Display='iter';
    opts.OutputFcn=@outputfun_fmincon;
    
    % Max functions evaluations and tolerance
    opts.MaxFunEvals=10^5;
    opts.MaxIter=5000; % 10^5;
    opts.TolFun=10^-7;
    opts.TolX=10^-8;
    % Gradient and algorithm choice
    opts.GradObj='on';
    opts.GradConstr='on';
    opts.DerivativeCheck='off';
    % opts.Algorithm='SQP';
    [change,W,exitflag,output,lambda,gradW]= fmincon(@objFun,start,[],[],[],[],[],[],@constFun_fmincon,opts);
    Vmin = reshape(change,dimension);
    output.fval = W;
end
end
