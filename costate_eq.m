function [P1, P2,Q1,Q2] = costate_eq(S,I,U,V,p,q)
L = 59; M =2001; h = 0.34482; dt = 0.04995;
gamma = @(x,y)  0.5054; %0.6;
beta = @(x,y)  0.2;%0.1做无控制的状态图就用0.4，做控制的时候就用0.2
k= @(x,y)    0.05;
a = @(x,y)    0.002;%因病死亡
mu = @(x,y) 0.2;

gamma1 = @(x,y) 1.7;
beta1 = @(x,y) 0.45;%0.45
k1= @(x,y)    0.05;
a1 = @(x,y)   0.02;
mu1 = @(x,y)   0.3;

P1=zeros(L,L,M);P2=zeros(L,L,M);

Q1=zeros(L,L,M);Q2=zeros(L,L,M);

for N = M:-1:2
    for i = 2:L-1
        for j = 2:1:L-1
            P1(i,j,N-1) = P1(i,j,N)+dt*(-((beta(i,j)*V(i,j,N)*(1+k(i,j)*V(i,j,N)))+mu(i,j))*P1(i,j,N)+beta(i,j)*V(i,j,N)*...
                        (1+k(i,j)*V(i,j,N))*P2(i,j,N))+0.05*(dt/(h^2))*(P1(i+1,j,N)+P1(i-1,j,N)-4*P1(i,j,N)+P1(i,j+1,N)+P1(i,j-1,N))...
             -(dt/(h^2))*( p(i,j,N)*(V(i+1,j,N) - V(i,j,N)*(P1(i+1,j,N)-P1(i,j,N)))+p(i,j,N)*(V(i,j+1,N)- V(i,j,N)*(P1(i,j+1,N)-P1(i,j,N))));


            P2(i,j,N-1) = P2(i,j,N)+dt*(-beta(i,j)*(1+2*k(i,j)*V(i,j,N))*S(i,j,N)*P1(i,j,N) + ...
                beta(i,j)*(1+2*k(i,j)*V(i,j,N))*S(i,j,N)*P2(i,j,N)-(a(i,j)+mu(i,j))*P2(i,j,N)+2)+0.05*(dt/(h^2))*...
                (P2(i+1,j,N)+P2(i-1,j,N)-4*P2(i,j,N)+P2(i,j+1,N)+P2(i,j-1,N))+(dt/(h^2))*...
                (S(i+1,j,N)*p(i+1,j,N)*(P1(i+1,j,N)-P1(i,j,N)) -  S(i,j,N)*p(i,j,N)*(P1(i,j,N)-P1(i-1,j,N))+...
                S(i,j+1,N)*p(i,j+1,N)*(P1(i,j+1,N)-P1(i,j,N)) - S(i,j,N)*p(i,j,N)*(P1(i,j,N)-P1(i,j-1,N)));


Q1(i,j,N-1) = Q1(i,j,N)+dt*(-((beta1(i,j)*I(i,j,N)*(1+k1(i,j)*I(i,j,N)))+mu(i,j))*Q1(i,j,N)+beta1(i,j)*I(i,j,N)*...
                        (1+k1(i,j)*I(i,j,N))*Q2(i,j,N))+0.05*(dt/(h^2))*(Q1(i+1,j,N)+Q1(i-1,j,N)-4*Q1(i,j,N)+Q1(i,j+1,N)+Q1(i,j-1,N))...
             -(dt/(h^2))*( q(i,j,N)*(I(i+1,j,N) - I(i,j,N)*(Q1(i+1,j,N)-Q1(i,j,N)))+q(i,j,N)*(I(i,j+1,N)- I(i,j,N)*(Q1(i,j+1,N)-Q1(i,j,N))));


            Q2(i,j,N-1) = Q2(i,j,N)+dt*(-beta1(i,j)*(1+2*k1(i,j)*I(i,j,N))*U(i,j,N)*Q1(i,j,N) + ...
                beta1(i,j)*(1+2*k1(i,j)*I(i,j,N))*U(i,j,N)*Q2(i,j,N)-(a1(i,j)+mu1(i,j))*Q2(i,j,N)+2)+0.05*(dt/(h^2))*...
                (Q2(i+1,j,N)+Q2(i-1,j,N)-4*Q2(i,j,N)+Q2(i,j+1,N)+Q2(i,j-1,N))+(dt/(h^2))*...
                (U(i+1,j,N)*q(i+1,j,N)*(Q1(i+1,j,N)-Q1(i,j,N)) -  U(i,j,N)*q(i,j,N)*(Q1(i,j,N)-Q1(i-1,j,N))+...
                U(i,j+1,N)*q(i,j+1,N)*(Q1(i,j+1,N)-Q1(i,j,N)) - U(i,j,N)*q(i,j,N)*(Q1(i,j,N)-Q1(i,j-1,N)));


        end
    end

    for j = 2:1:L-1
        P1(1,j,N-1) = P1(2,j,N-1);  
        P1(L,j,N-1) = P1(L-1,j,N-1);
        P2(1,j,N-1) = P2(2,j,N-1);  
        P2(L,j,N-1) = P2(L-1,j,N-1);

 Q1(1,j,N-1) = Q1(2,j,N-1);  
        Q1(L,j,N-1) = Q1(L-1,j,N-1);
        Q2(1,j,N-1) = Q2(2,j,N-1);  
        Q2(L,j,N-1) = Q2(L-1,j,N-1);

    end
    for i = 1:1:L
        P1(i,1,N-1) = P1(i,2,N-1);  P1(i,L,N-1) = P1(i,L-1,N-1);
        P2(i,1,N-1) = P2(i,2,N-1);  P2(i,L,N-1) = P2(i,L-1,N-1);

             Q1(i,1,N-1) = Q1(i,2,N-1);  Q1(i,L,N-1) = Q1(i,L-1,N-1);
        Q2(i,1,N-1) = Q2(i,2,N-1);  Q2(i,L,N-1) = Q2(i,L-1,N-1);
    end
end


