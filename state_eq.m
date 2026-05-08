function [S, I,U,V] = state_eq(I,V,p,q)
L = 59; M = 2001; h = 0.34482; dt =0.04995;
S = zeros(L,L,M);
U = zeros(L,L,M);
gamma = @(x,y)  0.5054; %0.6;
beta = @(x,y)  0.2;%0.1做无控制的状态图就用0.4，做控制的时候就用0.1
k= @(x,y)    0.05;
a = @(x,y)    0.002;%因病死亡
mu = @(x,y) 0.2;

gamma1 = @(x,y) 1.7;
beta1 = @(x,y) 0.45;%0.25
k1= @(x,y)    0.05;
a1 = @(x,y)   0.02;
mu1 = @(x,y)   0.3;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%第一层N = 1 时的情形
for i = 1:L
    for j = 1:L
        S(i,j,1) = initial_conditions_S(h*(i-1),h*(j-1));
        I(i,j,1) = initial_conditions_I(h*(i-1),h*(j-1));

        U(i,j,1) = initial_conditions_U(h*(i-1),h*(j-1));
        V(i,j,1) = initial_conditions_V(h*(i-1),h*(j-1));
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%开始迭代
%状态方程离散形式
for N = 1:1:M-1
    for i = 2:1:L-1
        for j = 2:1:L-1
            S(i,j,N+1)=S(i,j,N)+dt*(gamma(i,j)-beta(i,j)*S(i,j,N)*V(i,j,N)-beta(i,j)*k(i,j)*S(i,j,N)*(V(i,j,N))^2-mu(i,j)*S(i,j,N))...
                +(0.05*dt/(h^2))*(S(i+1,j,N)-4*S(i,j,N)+S(i-1,j,N)+S(i,j-1,N)+S(i,j+1,N))...
                +(dt/(h^2))*(p(i+1,j,N)*S(i+1,j,N)*(V(i+1,j,N) - V(i,j,N))-p(i-1,j,N)*S(i-1,j,N)*(V(i,j,N) - V(i-1,j,N))...
                +p(i,j+1,N)*S(i,j+1,N)*(V(i,j+1,N) - V(i,j,N)) - p(i,j-1,N)*S(i,j-1,N)*(V(i,j,N) - V(i,j-1,N)));

            I(i,j,N+1) = I(i,j,N) + dt*(beta(i,j)*S(i,j,N)*V(i,j,N)+beta(i,j)*k(i,j)*S(i,j,N)*((V(i,j,N))^2)-(mu(i,j)+a(i,j))*I(i,j,N))...
                +(0.05*dt/(h^2))*(I(i+1,j,N) - 4*I(i,j,N)+I(i-1,j,N)+I(i,j-1,N)+I(i,j+1,N));

  U(i,j,N+1)=U(i,j,N)+dt*(gamma1(i,j)-beta1(i,j)*U(i,j,N)*I(i,j,N)-beta1(i,j)*k1(i,j)*U(i,j,N)*(I(i,j,N))^2-mu1(i,j)*U(i,j,N))...
                +(0.05*dt/(h^2))*(U(i+1,j,N)-4*U(i,j,N)+U(i-1,j,N)+U(i,j-1,N)+U(i,j+1,N))...
                +(dt/(h^2))*(q(i+1,j,N)*U(i+1,j,N)*(I(i+1,j,N) - I(i,j,N))-q(i-1,j,N)*U(i-1,j,N)*(I(i,j,N) - I(i-1,j,N))...
                +q(i,j+1,N)*U(i,j+1,N)*(I(i,j+1,N) - I(i,j,N)) - q(i,j-1,N)*U(i,j-1,N)*(I(i,j,N) - I(i,j-1,N)));

            V(i,j,N+1) = V(i,j,N) + dt*(beta1(i,j)*U(i,j,N)*I(i,j,N)+beta1(i,j)*k(i,j)*U(i,j,N)*((I(i,j,N))^2)-(mu1(i,j)+a1(i,j))*V(i,j,N))...
                +(0.05*dt/(h^2))*(V(i+1,j,N) - 4*V(i,j,N)+V(i-1,j,N)+V(i,j-1,N)+V(i,j+1,N));

        end
    end
    for j = 2:1:L-1
        S(1,j,N+1) = S(2,j,N+1);
        S(L,j,N+1) = S(L-1,j,N+1);
        I(1,j,N+1) = I(2,j,N+1);
        I(L,j,N+1) = I(L-1,j,N+1);
    U(1,j,N+1) = U(2,j,N+1);
        U(L,j,N+1) = U(L-1,j,N+1);
        V(1,j,N+1) = V(2,j,N+1);
        V(L,j,N+1) = V(L-1,j,N+1);

    end
    for i = 1:1:L
        S(i,1,N+1) = S(i,2,N+1);
        I(i,1,N+1) = I(i,2,N+1);

U(i,1,N+1) = U(i,2,N+1);
        V(i,1,N+1) = V(i,2,N+1);

    end
    for i = 1:1:L
        S(i,L,N+1) = S(i,L-1,N+1);
        I(i,L,N+1) = I(i,L-1,N+1);

U(i,L,N+1) = U(i,L-1,N+1);
        V(i,L,N+1) = V(i,L-1,N+1);

    end
end
















