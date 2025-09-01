scheme='C2g0';

% Prolate: 0.60 <= v0 <= 0.99
% Compute the genus 0 W-minimizer with v0=0.80
cmesh = MakeTetrahedron(3);
cmesh{1} = normr(cmesh{1});
v0 = 0.80;
[Vopt] = Wmincon_SS(cmesh,v0,[],scheme,10^-7,10^-7,'fmincon',1);
cmesh{1} = Vopt;
eval(sprintf('save Figure15/Genus0Prolate/cmesh(v0=%0.2f).mat cmesh',v0));

solver='granso'; % faster than fmincon(), should try snopt
load Figure15/Genus0Prolate/cmesh(v0=0.80).mat
for v0=0.80:-.01:.60 % v0 = .99:-.01:.60
    [Vopt] = Wmincon_SS(cmesh,v0,[],scheme,10^-7,10^-7,solver);
    cmesh{1} = Vopt;
    eval(sprintf('save Figure15/Genus0Prolate/cmesh(v0=%0.2f).mat cmesh',v0));
end
load Figure15/Genus0Prolate/cmesh(v0=0.80).mat
for v0=0.81:.01:.99
    [Vopt] = Wmincon_SS(cmesh,v0,[],scheme,10^-7,10^-7,solver);
    cmesh{1} = Vopt;
    eval(sprintf('save Figure15/Genus0Prolate/cmesh(v0=%0.2f).mat cmesh',v0));
end

% plot W vs v0, 0.60 <= v0 <= 0.99
V0=[]; W=[];
for v0 = .99:-.01:.60
    eval(sprintf('load Figure15/Genus0Prolate/cmesh(v0=%0.2f).mat',v0));
    mesh = Precompute_SS(cmesh, scheme, 10^-7, 10^-7);
    [W0, A, Vol, M, dW, dA, dVol, dM] = WAVM_SS(mesh);
    [v0 3*Vol*A^(-3/2)*sqrt(4*pi)]
    V0=[V0 v0]; W=[W W0];
end
plot(V0,W), hold on
plot([0,1],[4*pi,4*pi],'r--', 'LineWidth',3) % ground state

% Stomatocyte
% Compute the genus 0 W-minimizer with v0=0.30
cmesh = MakeTetrahedron(3);
cmesh{1} = normr(cmesh{1});
v0 = 0.30;
[Vopt,output] = Wmincon_SS(cmesh,v0,[],scheme,10^-7,10^-7,'fmincon');
cmesh{1} = Vopt;
eval(sprintf('save Figure15/Genus0Stomatocyte/cmesh(v0=%0.2f).mat cmesh',v0));
%
load Figure15/Genus0Stomatocyte/cmesh(v0=0.30).mat
for v0=0.31:.01:.62
    [Vopt,output] = Wmincon_SS(cmesh,v0,[],scheme,10^-7,10^-7,solver);
    cmesh{1} = Vopt;
    eval(sprintf('save Figure15/Genus0Stomatocyte/cmesh(v0=%0.2f).mat cmesh',v0));
end
%
load Figure15/Genus0Stomatocyte/cmesh(v0=0.30).mat
for v0=0.29:-.01:.01
    [Vopt,output] = Wmincon_SS(cmesh,v0,[],scheme,10^-7,10^-7,solver);
    cmesh{1} = Vopt;
    eval(sprintf('save Figure15/Genus0Stomatocyte/cmesh(v0=%0.2f).mat cmesh',v0));
end
