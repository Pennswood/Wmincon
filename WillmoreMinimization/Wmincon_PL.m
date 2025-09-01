function [Vmin,output]= Wmincon_PL(cmesh, v0, m0, Scheme, solver, sigma, FIX)
% Wmincon_PL - find a constrained Willmore minimizer using a PL method
%  Usage
%    [Vmin]= Wmincon_PL(cmesh, v0, m0, Scheme);
%  Inputs
%    cmesh       control mesh of a piecewise linear (PL) surface
%    v0          reduced volume
%                v0 = 1: round sphere
%                v0 = 0: connected double sphere 
%    m0          reduced total mean curvature/4/pi
%    Scheme      Name of discrete Willmore energy: 'HKS', 'HKS0', 'MDSB' or 'Bobenko'
%    solver      Choice of optimization solver 'fmincon' (default) or 'granso'
%  Outputs
%    Vmin        computed minimizer
%
%  Example:
%      cmesh = MakeTetrahedron(3); cmesh{1} = normr(cmesh{1});
%      Vmin=Wmincon_PL(cmesh, 0.8, 1, 'HKS');
%      cmesh{1} = Vmin; RenderMesh(cmesh);
%

if ~exist('FIX','var')
    % FIX = 'Null';
    FIX = 'Area';
    % FIX = 'FirstFace7'; % not implemented when v0 and/or m0 are constrained
    % FIX = 'FirstFace6'; % fix the location and orientation of the first face, and
                          % also the area when v0 and m0 are unconstrained
end

if exist('sigma','var') && (isempty(sigma) || sigma==0)
    clear sigma; 
end

if exist('sigma','var') && isempty(v0) && isempty(m0) && strcmp(FIX,'Null')
    disp('Warning: meaningless to peanalize by harmonic energy without fixing the scale.');
end

VarInds=(1:length(cmesh{1}(:)))';
if strcmp(FIX,'FirstFace6')
    % constrain the three vertices in the first face to be [0 0 0; * 0 0; * * 0]
    [cmesh{1},VarInds]=FixFace(cmesh{1},cmesh{2}(1,:),6);
end
if strcmp(FIX,'FirstFace7')
    % constrain the three vertices in the first face to be [0 0 0; 1 0 0; * * 0]
    if ~isempty(v0) || ~isempty(m0)
        error('FIX=''FirstFace7'' not implemented when v0 or m0 is specificed.');
    end
    [cmesh{1},VarInds]=FixFace(cmesh{1},cmesh{2}(1,:),7);
end
if strcmp(FIX,'Planar') % only for mathematical exploration
    if ~isempty(v0) || ~isempty(m0)
        error('FIX=''planar'' is for research purpose and is not supposed to use with v0 or m0 constraint(s).');
    end
    [cmesh{1},VarInds]=FixPlanar(cmesh{1});
end

% Compute the area of the initial mesh. If FIX_AREA = true, we will 
% constrain the W-minimizer to have the same area.
[A0,~] = A_PL(cmesh);

cmesh = Precompute_PL(cmesh);
if ~isempty(v0)
    V0 =4*pi/3*(A0/4/pi)^1.5*v0;
end
if ~isempty(m0)
    M0 = 4*pi*m0*(A0/4/pi)^.5;
end

% Shape input mesh into a column vector
start=cmesh{1}(VarInds);

%% Set other minimization constraints

%% Values to avoid repeated computation
myW=[]; mygradW=[];
myA=[]; mygradA=[]; myV=[]; mygradV=[]; myM=[]; mygradM=[];

changeJar{1,1}='change';
changeJar{2,1}='Willmore';

jarCounter=0;

%% Compute objective and constraints
    function [W,gradW] = objFun(change)
        cmesh{1}(VarInds) = change;
        % 
        [myW,mygradW] = W_PL(cmesh,Scheme);  
        W=myW;
        gradW=mygradW(VarInds);
        %
        if exist('sigma','var')
            [E,dE] = HE_PL(cmesh);
            W=W+sigma*E;
            gradW=gradW+sigma*dE(VarInds);
        end
        if strcmp(solver,'snopt'), gradW = gradW'; end
    end

    function [ce,ce_grad] = constFun(change)
        cmesh{1}(VarInds) = change;
        % 
        % Now compute constraint functions
        [myA, mygradA] = A_PL(cmesh);
        ce(1,1) = myA-A0;
        ce_grad = mygradA(VarInds);
        %
        if exist('V0','var')
            [myV, mygradV] = V_PL(cmesh);
            ce(2,1) = myV-V0; 
            ce_grad=[ce_grad,mygradV(VarInds)]; 
        end
        %
        if exist('M0','var') 
            [myM,mygradM] = M_PL(cmesh,'Steiner');
            
            ce(3,1) = myM-M0; 
            ce_grad=[ce_grad,mygradM(VarInds)]; 
        end
        if strcmp(solver,'snopt'), ce_grad = ce_grad'; end
    end

    function [c,ceq,gradc,gradceq] = constFun_fmincon(change)
        [ceq,gradceq] = constFun(change);
        c=[]; gradc=[];
    end

    function stop = outputfun_fmincon(change,optimValues,state)
        if strcmp(state,'iter')
            V=cmesh{1}; V(VarInds) = change;          
            jarCounter=jarCounter+1;
            if(mod(jarCounter,20)==0)
                changeJar{1,ceil(jarCounter/20)+1}=V;
                changeJar{2,ceil(jarCounter/20)+1}=optimValues.fval;
                save changeJar changeJar;
            end
            stop=false;
        else
            stop=false;
        end
    end

%% save data function (output function)
    function halt = outputfun_granso( iter, change, penaltyfn_parts, d,        ...
            get_BFGS_state_fn, H_regularized,   ...
            ls_evals, alpha,                    ...
            n_gradients, stat_vec, stat_val,    ...
            fallback_level)
        V=cmesh{1}; V(VarInds) = change; 
        jarCounter=jarCounter+1;
        if(mod(jarCounter,50)==0)
            changeJar{1,ceil(jarCounter/50)+1}=V;
            changeJar{2,ceil(jarCounter/50)+1}=penaltyfn_parts.f;
            save changeJar changeJar;
        end
        halt=false;
    end

% Default solver is granso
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
    if isempty(v0) && isempty(m0) && (strcmp(FIX,'FirstFace7')||strcmp(FIX,'Null'))
        soln = granso(nvars,@objFun,[], [] ,opts);
    else
        soln = granso(nvars,@objFun,[],@constFun,opts);
    end
    % 
    output = soln;
    % Reshape the output into an array
    Vmin = cmesh{1};
    Vmin(VarInds) = soln.final.x;
elseif strcmp(solver,'snopt')
    snscreen on;
    % snprint('Wmincon_PL_SNOPT.out');
    snspec('Wmincon_PL_SNOPT.spc');
    %
    if isempty(v0) && isempty(m0) && (strcmp(FIX,'FirstFace7')||strcmp(FIX,'Null'))
        [change,W,~,~] = snsolve(@objFun,start,[],[],[],[],[],[]);
    else
        [change,W,~,~] = snsolve(@objFun,start,[],[],[],[],[],[],@constFun_fmincon);
    end
    Vmin = cmesh{1};
    Vmin(VarInds) = change;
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
    if isempty(v0) && isempty(m0) && (strcmp(FIX,'FirstFace7')||strcmp(FIX,'Null'))
        [change,W,~,output,~,~]= fmincon(@objFun,start,[],[],[],[],[],[],[],opts);
    else
        [change,W,~,output,~,~]= fmincon(@objFun,start,[],[],[],[],[],[],@constFun_fmincon,opts);
    end
    Vmin = cmesh{1};
    Vmin(VarInds) = change;
    output.fval = W;
end

end
%
% Copyright (c) 2017 Patrick Brogan, Yilin Yang and Thomas Yu
%