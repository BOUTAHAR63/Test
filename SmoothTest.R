
library(MASS)
library(vars)
library(strucchange)

mg=20
a=-3
b=3
grille=seq(a,b, length=mg)  ### grille sur laquelle le statistique Tn est calculee

######################################################@
#Polynomes d'Hermite jusqu'à l'ordre d aux points x
#######################################################

# x---serie de donnees
# d---degre maximal des polynomes (>2)

herm = function(x,d=10)
{

	HH= H= matrix(NA,length(x),d)
	HH[,1] =x
	HH[,2] = (x^2-1)
	for(k in 3:d)
		HH[,k]=(x * HH[,k-1] - (k-1)*HH[,k-2])
	for(k in 1:d)
		H[,k]=HH[,k] / (sqrt(factorial(k)))
	H
}
 

#####################################################################################

##### autocovariance empirique d'ordre k d'un processus (obs) #######

autocov =function(obs,k)
{
m=mean(obs)
nn=length(obs)
c=0
nk = nn-k
for (t in 1:nk)  c= c+ (obs[t+k] - m)*( obs[t]-m )
c=c/nn
c
}


################################################################################################# 
###  Estimateur  de  la densité spectrale en 0 d'un processus linéaire avec la fenêtre de Parzen et le choix optimal du paramètre de troncature q (voir Boutahar 2009) ####

densite = function(obs)   
{ 
nn=length(obs)
fit =arima0(obs,order=c(1,0,0))
a= fit$coef[[1]]
q= (  ( 6*(1- a^2)*nn )  / (   (1- a^2)^2  ) )^(1/5)
q= floor(q)
#print(q)
dens= autocov(obs,0)
for (k in 1:q)
dens = dens + 2*( 1-( k/(q+1) )^2)* autocov(obs,k)

dens/(2*pi)
}

###################################################################################################
###################### Statistique de test pour theta connu, theta dans [0,1] (equation 8) 

###########################


#calcul de la séquence de statistiques de tests pour ktheta allant de 1 à d(n)=10 #

Utheta=function(obs,theta)
{
	d=10   #nombre de statistiques
	nn=length(obs)
	r=floor(nn*theta)
	if(theta <1/nn)
	{
	Ustheta=rep(0,d)
	}
	
	if(theta ==1)
	{
	Ustheta=rep(0,d)
	}
		
	if((1/nn <=theta)&(theta<1))
	{
	va=( herm(obs[1:r],d) * exp(-0.5 * obs[1:r]^2) )/sqrt(2*pi)
	a=apply(va,2,sum)/r
	vb=(herm(obs[(r+1):nn],d) * exp(-0.5 * obs[(r+1):nn]^2) )/sqrt(2*pi)
	b=apply(vb,2,sum)/(nn-r)		
	vst=(a-b)*sqrt( ( (r*(nn-r))/(nn^{3/2}) )^2)

 

	Ustheta=cumsum(vst^2)    # sequences des dn=10 statistiques de test pour theta fixe

	# calcul de la statistique de test U(k,theta) renormalisée, optimisée en K à theta fixé

	Y=( herm(obs,d) * exp(-0.5 * obs^2) )/sqrt(2*pi)  # calcul des processus Ykt=Qtilde_k(Xt), k=1,...d
	Lthetaj=Ustheta-(1:d)*log(nn) # critère  de Schwarz
	indexj=seq(1,d)
	K=which.max(Lthetaj)        # indice max à theta fixé
	#print('K=', K)
	if (theta== 0.14)
	{
	plot(indexj, Lthetaj , type="l", col="blue", main=" Behavior of  Schwarz's selection rule under H0, theta= 0.14")
	abline(v=K, col="red")
	}
	if (theta== 0.42)
	{
	plot(indexj, Lthetaj , type="l", col="blue", main=" Behavior of  Schwarz's selection rule under H0, theta= 0.42")
	abline(v=K, col="red")
	}
	if (theta== 0.7)
	{
	plot(indexj, Lthetaj , type="l", col="blue", main=" Behavior of  Schwarz's selection rule under H0, theta= 0.7")
	abline(v=K, col="red")
	}

	if (theta==0.84)
	{
	plot(indexj, Lthetaj , type="l", col="blue", main=" Behavior of  Schwarz's selection rule under H0, theta= 0.84")
	abline(v=K, col="red")
	}
	ls=Ustheta[K]/(2*pi*densite(Y[,1]))    # statistique de test principale renormalisée optimisée à theta fixé
	}

	list( utheta=ls, Ktheta=K)	
}
	
##################################################################################################
#### Statistiques de test finales pour theta inconnu (on prend un=sqrt(n) dans les simus) (equation 9)####
#################################################################################################
Ust=function(obs,un)	
{
	nn=length(obs)

	Ut=numeric(floor(nn-un)-floor(un)+1)
 
	for(i in 1:(floor(nn-un)-floor(un)+1)) 
	{
	#print( (i+floor(un)-1) /nn )	
	Ut[i]=Utheta(obs,theta=(i+floor(un)-1)/nn)$utheta    #  séquence de stat optimisée en K(theta) aux # theta
 
	}
	# statistique principale 
	Utr=sqrt(Ut) # sequence des stats de tests principale � optimiser en theta
	Uu=max(Utr)   # statistique de test finale (equation 9)
	Uind=which.max(Utr)    # indice de position de la stat Uu dans le vecteur Utr
	Uthetmax=(Uind+floor(un)-1)/nn     #theta max pour U



	list( U=Uu, tmax_u=Uthetmax)
}

#######################################################################
# fdr de la Loi limite approchée (somme tronquée à L) de la statistique U
###########################################################################

Kolmogorov = function(u,L)
{
	s=1
	for (k in 1:L) s= s+ 2*((-1)^k)*exp(- 2*(k*u)^2  )
	s
}



###########################################################################
##### Statistique de test de Lee and Na (2003) pour theta connu
#############################################################################
library(ks)

Ttheta=function(obs,theta)
{   
	nn=length(obs)
   	hn= (log(log(nn)))*nn^(-1/5)
	r=floor(nn*theta)
    	r1=r+1
	if(theta <1/nn)
	{
	Ttheta=rep(0,10)
	}
	
	if(theta ==1)
	{
	Ttheta=rep(0,10)
	}
		
	if((1/nn <=theta)&(theta<1))
	{
	fn=kde(obs,xmin=min(obs),xmax=max(obs), eval.points=grille) # noyau pour f sur une grille de 401 points aleatoires, fenetre calculee par plug-in selector (WJ) 
	fhat=kde(obs[1:r],h=hn, eval.points=grille)    # noyau pour f1 meme fenetre que f meme grille
	fstarhat=kde(obs[r1:nn],h=hn, eval.points=grille) # noyau pour f2 meme fenetre que f meme grille
	dthetax= sqrt( (nn*hn*2*sqrt(pi)/fn$estimate) )*(r/nn)*((nn-r)/nn)*(fhat$estimate-fstarhat$estimate)   
    ### j'ai corrigé il y avait r au lieu de r/n
	Tthe=max(abs(dthetax))  # max de d(theta,xi) sur les xi
	list(Tn=Tthe,sm=length(fn$eval.points))
	}

}
#NB: est ce pertinent de prendre les memes points (evalpoints)?

######################################################################################################
#### Statistique de test de Lee et Na pour theta inconnu (on prend un=sqrt(n) dans les simus)####
#########################################################################################################
Tst=function(obs,un)	
{
	nn=length(obs)
	Tt=numeric(floor(nn-un)-floor(un)+1)

	for(i in 1:(floor(nn-un)-floor(un)+1)) 
	{
	Tf=Ttheta(obs,theta=(i+floor(un)-1)/nn) # sequence des (d(theta, xi)) pour les différents theta
	Tt[i]=Tf$Tn    # stat de test pour chaque theta (max sur les xi)
	Sm=Tf$sm    # nombres de points évalués

	}
	Tind=which.max(Tt) # indice de position du theta max	
	Ts=max(Tt)     # statistique maximale en theta
	thetmax=(Tind+floor(un)-1)/nn # valeur du theta maximal
	list(Ttt=Tt, Tn=Ts, thet=thetmax, sm=Sm)

}

# la fdr de la Loi limite approchée (somme tronquée à K) de la statistique T de Li and Na est F^m 
#où m est le nombre de xi (Sm) et F est la loi approché de notre stat





############################################################################

##### Modeles ######

model=function(nn, mod,a,ss, a01, a02, a11, a12)    
### premier regime Y_t = a01+ a11Y_[t-1} +  epsilon_t, deuxième regime Y_t = a02+ a12Y_[t-1} +  sigma epsilon_t

{
	if(mod=="WN")    # bruit blanc (a01=a11=a02=a12=0)
	{X1=rnorm(floor(nn/2))	
	X2=a+ss*rnorm(nn-floor(nn/2))
	}
	if(mod=="AR")  # 
	{X1=a01+arima.sim(list(ar=a11),n=floor(nn/2), sd=ss)
	 X2=a02+arima.sim(list(ar=a12),n=nn-floor(nn/2), sd=ss)
	}
X=c(X1,X2)
}


#####################################################################################################
# niveaux et puissances du test

test=function(KK, nn, mod,a,ss, a01, a02, a11, a12)

{
	rejet1u=0
	rejet1ln=0
	rejetchange=0	
	for(k in 1:KK)
		{	
		X=model(nn, mod,a,ss, a01, a02, a11, a12)
		plot(X,type="l")
		#statistique de test
		US=Ust(X, sqrt(length(X)))
		TS=Tst(X,sqrt(length(X)))
		Ustat=US$U
		Tstat=TS$Tn      
		change=Fstats(X~1)
        	tchange= sctest(change)
		print(k)		
		#Calcul des niveaux (ou puissances)	
		pvalueU = 1- Kolmogorov(Ustat,30)
		pvalueln=1-Kolmogorov(Tstat,30)^(mg)
		pvaluechange= tchange[[2]]
		if (pvalueU < 0.05) {rejet1u = rejet1u +1}
		if (pvalueln < 0.05) {rejet1ln = rejet1ln +1}
		if (pvaluechange < 0.05) {rejetchange = rejetchange +1}
		}

list( poweru=100 *rejet1u /KK, powerln=100 *rejet1ln /KK, powerchange=100 *rejetchange /KK)

}
KK=1000
sizepower=test(KK, 500,"AR",a=0,ss=1,a01=0,a02=1,a11=0.3,a12=0.4)
sizepower


 


