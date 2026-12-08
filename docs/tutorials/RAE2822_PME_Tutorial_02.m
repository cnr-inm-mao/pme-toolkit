% RAE2822 geometry-only PME tutorial (educational reference calculation).
% Run from the directory containing rae2822_uiuc.csv.
% UIUC coordinates: https://m-selig.ae.illinois.edu/ads/coord/rae2822.dat
% Published Hicks-Henne exponents; teaching coefficient range +/-0.1.
% Not an exact WG2AER/Zenodo benchmark reproduction.
clear; clc; close all;
D = readmatrix('rae2822_uiuc.csv','NumHeaderLines',1);
x=D(:,1); yu=D(:,2); yl=D(:,3); K=numel(x);
p=[0.431 0.757 1.357];
B=0.1*sin(pi*x.^p).^3; B([1 end],:)=0;
A=blkdiag(B,B); g0=[yu;yl];
q=[-0.1 0 0.1]; [u1,u2,u3,u4,u5,u6]=ndgrid(q,q,q,q,q,q);
U=[u1(:),u2(:),u3(:),u4(:),u5(:),u6(:)]';
G=g0+A*U; thickness=G(1:K,:)-G(K+1:end,:);
assert(all(thickness(2:end-1,:)>0,'all'));
figure; plot(x,B,'LineWidth',1.5); xlabel('x/c'); ylabel('Shape function'); legend('p=0.431','p=0.757','p=1.357'); grid on;
figure; hold on;
for j=1:7:size(U,2)
    plot(x,G(1:K,j),'Color',[0.75 0.82 0.90]); plot(x,G(K+1:end,j),'Color',[0.75 0.82 0.90]);
end
plot(x,yu,'k','LineWidth',1.5); plot(x,yl,'k','LineWidth',1.5); axis equal; xlabel('x/c'); ylabel('y/c'); grid on;
gm=mean(G,2); um=mean(U,2); Gc=G-gm; Uc=U-um;
[Phi,S,V]=svd(Gc,'econ'); s=diag(S); r=sum(s>s(1)*max(size(Gc))*eps);
Phi=Phi(:,1:r); V=V(:,1:r); s=s(1:r);
lambda=s.^2/size(U,2); rho=cumsum(lambda)/sum(lambda);
N=find(rho>=0.95,1);
while N<r && abs(lambda(N+1)-lambda(N))<=1e-10*lambda(N), N=N+1; end
Bnative=Uc*V(:,1:N)*diag(1./s(1:N)); scores=Phi(:,1:N)'*Gc;
Uhat=um+Bnative*scores; Ghat=gm+Phi(:,1:N)*scores; Gregen=g0+A*Uhat;
assert(max(abs(Ghat-Gregen),[],'all')<1e-12);
fprintf('Retained modes: %d / %d; geometric variance: %.6f%%\n',N,r,100*rho(N));
assert(max(abs(A*Bnative-Phi(:,1:N)),[],'all')<1e-12);
rho_regen=norm(Gregen-mean(Gregen,2),'fro')^2/norm(Gc,'fro')^2;
assert(abs(rho_regen-rho(N))<1e-12);
fprintf('Original variance recovered through parameterizer: %.6f%%\n',100*rho_regen);
fprintf('Fraction of retained variance recovered: %.6f%%\n',100*rho_regen/rho(N));
fprintf('Maximum reduced geometry discrepancy: %.3e\n',max(abs(Ghat-Gregen),[],'all'));
alpha_new=.37*scores(:,1)+.21*scores(:,floor(size(U,2)/3)+1);
u_new=um+Bnative*alpha_new; g_new=g0+A*u_new;
assert(max(abs(g_new-(gm+Phi(:,1:N)*alpha_new)))<1e-12);
fprintf('New point within teaching coefficient bounds: %d\n',all(abs(u_new)<=.1));
t_new=g_new(1:K)-g_new(K+1:end);
fprintf('New point positive sampled interior thickness: %d\n',all(t_new(2:end-1)>0));
figure; plot(1:r,100*rho,'o-'); yline(95,'--'); xlabel('Retained modes'); ylabel('Cumulative geometric variance (%)'); grid on;
j=1;
figure; hold on;
plot(x,G(1:K,j),'b-',x,G(K+1:end,j),'b-');
plot(x,Ghat(1:K,j),'k--',x,Ghat(K+1:end,j),'k--');
plot(x,Gregen(1:K,j),'r:',x,Gregen(K+1:end,j),'r:');
axis equal; grid on; xlabel('x/c'); ylabel('y/c');
figure; bar(100*[rho(N),rho_regen]); xticklabels({'Selected','Regenerated'}); ylabel('Original geometric variance (%)'); ylim([0 103]); grid on;
