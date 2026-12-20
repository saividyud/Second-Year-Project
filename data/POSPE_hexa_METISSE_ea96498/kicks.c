#include <stdio.h>
#include <math.h>
#include "nrutil.h"
#include "HTI.h"
#include <stdlib.h>
#include <time.h>


double Roche(double r,double q);

extern int kmax,kount,flgout;
extern double *xp,**yp, dxsav,**vp,*ve;

extern int Ndis,Nlin,Ndis2,Nlin2,Nlin3;
extern double *tdis,*tdis2,*tdis3;
extern double *timeSSE,*MtSSE,*logRSSE,*timeSSE2,*MtSSE2,*logRSSE2,*spinSSE,*spinSSE2,*typeSSE,*typeSSE2; //*typeSSE,*MoSSE,*MtSSE,*logLSSE,*logRSSE,*logTSSE,*McSSE,*MenvSSE,*epochSSE,*spinSSE;
extern double *dmdtvec,*tofdmdtvec,*dRdtvec,*mvec,*Rvec,*dmdtvec2,*tofdmdtvec2,*dRdtvec2,*mvec2,*Rvec2;
extern double *timeSSE3,*typeSSE3,*MoSSE3,*MtSSE3,*logLSSE3,*logRSSE3,*logTSSE3,*McSSE3,*MenvSSE3,*epochSSE3,*spinSSE3;
extern int *indexdis,*indexdis2,indexdis3; //this is the index of discontinutites
extern double R1f,R2f;
extern int Nvar;
extern double t_inter;
extern double *spinvec,*spinvec2,*dspindtvec,*dspindtvec2;

double *rotate(double *rvec, double Omega, double inc, double omega){
	double *rvecn = vector(1,3);

	rvecn[1] = rvec[1] * ( cos(omega)*cos(Omega) - cos(inc)*sin(omega)*sin(Omega) ) + rvec[2] * ( -cos(Omega)*sin(omega) - cos(inc)*cos(omega)*sin(Omega) ) + rvec[3] * ( sin(inc)*sin(Omega) );
	rvecn[2] = rvec[1] * ( cos(inc)*cos(Omega)*sin(omega) + sin(Omega)*cos(omega) ) + rvec[2] * ( cos(inc)*cos(omega)*cos(Omega) - sin(omega)*sin(Omega) ) + rvec[3] * ( -cos(Omega)*sin(inc) );
	rvecn[3] = rvec[1] * ( sin(inc)*sin(omega) ) + rvec[2] * ( cos(omega)*sin(inc) ) + rvec[3] * ( cos(inc) );

	return rvecn;
}

double ranc(unsigned int *seed) {
    srand(*seed);
    double number = (double)rand() / RAND_MAX;
    *seed = (unsigned int)time(NULL);  // Update the seed
    return number;
}

void kicks(double ystart[], int n_eqs, double x1, double x2, double tMS, long idu)
{

	//fprintf(stderr, " Are you here? Start\n");



	float ran1(long *);  
	float ran2(long *); 
	long idum= -idu;
	// int idum= 1;

	unsigned int seedc = 1;
	fprintf(stderr, " idum = %ld \n", idum);

	fprintf(stderr, "ran2(&idum)22 = %le \n",ran2(&idum));


	// Now you can call ran2 with idum


	double kepler(double ecc, double mean_anom); 
	double dspindt(double t, double spin);
	double dspindt2(double t, double spin2);

	double meanAno1,eccAno1,meanAno2,eccAno2,trueAno1,trueAno2;
	double m1prekick,m1postkick,m2prekick,m2postkick,m3prekick,m3postkick,m_beta;

	double vk,vr,vc,uk,a1n,a2n,imun,e1n,e2n,V3,Vc3,*G1n,*G2n,h1n,h2n,*Gtotn,thetak,alphak,G1nm,G2nm,Gtotnm,h1,h2,Omega1,Omega2,Omega1n,Omega2n;
	double *rvec1,r1,r1x,r1y,r1z,*rvec3,r3,r3x,r3y,r3z,r1m,r3m,i1n,i2n,Hsqn,theta1n,theta2n,sinomf1n,cosomf1n,sinomf2n,cosomf2n,omf1n,omf2n;
	double *rvec1r,*rvec3r,rvec1rm,rvec3rm,*rvec3rn,rvec3rnm;
	double fpa1,fpa3,eta1,eta3;
	double v1x,v1y,v1z,*vvec1,*vvec1r,v3x,v3y,v3z,*vvec3,*vvec3r,*vvec3rn,vvec3rn_m,*vvec1rn,vvec1rn_m;
	double h1x,h1y,h1z,*hvec1,*hvec1r,h3x,h3y,h3z,*hvec3,*hvec3r,*hpre,hpre2;
	double vk1x,vk1y,vk1z,*vkvec1,*vkvec1r,r3crossV3n_m,trueAno1n,trueAno2n,om1n,om2n;
	double *evec1r,*evec3r,evec1rm,evec3rm,*nvec1r,*nvec3r,nvec1rm,nvec3rm,*h1test,*h2test;
	double Pmax, v_ave, v_sig, v_test, v_prob, v_count, prob_test;

	int k_f=0;

	double Ztot_t, Ytot_t, Xtot_t, dspintot1dt, dspintot2dt;

	void linint(double *xa,double *ya,int n,double x,double *y);

	double R1n, R2n;
	double type1,type2,type3;
	double type1n,type2n,type3n;

	int j;
	double x,*y;

	double e1,e2,g1,g2,htot,R1,R2,m1,m2,m3,m12,m123,G1,G2,a1,a2,L1,L2,Roche1,Roche2,i1,i2,i,imu,Hsq,H1,H2;
	double spin1h,spin1e,spin1q,spin2h,spin2e,spin2q,spintot,spintot2,spinDh,spinDh2,gamma,gamma2,beta,beta2,spin1,spin2;
	double dspin1edt,dspin1qdt,dspin1hdt,dspin2edt,dspin2qdt,dspin2hdt;
	dspin1edt=dspin1qdt=dspin1hdt=dspin2edt=dspin2qdt=dspin2hdt=0.;
	y=vector(1,n_eqs);
	x=x1;

	//fprintf(stderr, " Are you here? Start2\n");

	rvec1 = vector(1,3);
	rvec3 = vector(1,3);
	rvec1r = vector(1,3);
	rvec3r = vector(1,3);
	rvec3rn = vector(1,3);

	vvec1 = vector(1,3);
	vvec3 = vector(1,3);
	vvec1r = vector(1,3);
	vvec1rn = vector(1,3);
	vvec3r = vector(1,3);
	vvec3rn = vector(1,3);

	vkvec1 = vector(1,3);
	vkvec1r = vector(1,3);

	hvec1 = vector(1,3);
	hvec3 = vector(1,3);
	hvec1r = vector(1,3);
	hvec3r = vector(1,3);

	G1n = vector(1,3);
	G2n = vector(1,3);
	Gtotn = vector(1,3);

	hpre = vector(1,3);

	evec1r = vector(1,3);
	evec3r = vector(1,3);
	nvec1r = vector(1,3);
	nvec3r = vector(1,3);
	h1test = vector(1,3);
	h2test = vector(1,3);

	//fprintf(stderr, " Are you here? Start3\n");
       	
	for (j=1;j<=n_eqs;j++) y[j]=ystart[j];

	//fprintf(stderr, " Are you here? Mid\n");

	k_f = kount;

	//read conditions
	e1 = sqrt(y[1]*y[1] + y[2]*y[2]);
	e2 = sqrt(y[3]*y[3] + y[4]*y[4]);
	g1 = atan2(y[1],y[2]);
	g2 = atan2(y[3],y[4]);
	fprintf(stderr, "g1 = %le \n",g1);
	fprintf(stderr, "g2 = %le \n",g2);
	htot=y[8];
	if (x > 0.1 && SSE1 == 0){
		  linint(timeSSE,logRSSE,Nlin,x,&R1);
		  R1= pow(10.,R1);
		  R1*=Rsun;
		}
	else R1=y[15];
	m1=y[16];
	m3=y[21];//ve[4];
	G1=y[17];
	G2=y[18];
	if (x > 0.1 && SSE2 == 0){
		  linint(timeSSE2,logRSSE2,Nlin2,x,&R2);
		  R2= pow(10.,R2);
		  R2*=Rsun;
		}
	else R2=y[19];
	m2=y[20];
	m12 = m1 + m2;
	m123 = m1 + m2 + m3;
	a1= SQR(htot)/ (k2 * (m1+m2) *(1-SQR(e1)));
	L1= G1/sqrt(1-SQR(e1));
	L2= G2/sqrt(1-SQR(e2));
	a2 = SQR(G2 / ( (m1+m2)*m3 ) ) *(m1+m2+m3) / (k2 *(1-SQR(e2)));
	Roche1=Roche(R1,m1/(m2+m1));
	Roche2=Roche(R2,m2/(m1+m2));
	if(fabs(y[5])<=1)    i1=acos(y[5]);
	else if(y[5]>1)      i1 = 0.0;
	else if(y[5]<1)      i1 = M_PI;
	if(fabs(y[6])<=1)    i2=acos(y[6]);
	else if(y[6]>1)      i2 = 0.0;
	else if(y[6]<1)      i2 = M_PI;
	if(fabs(y[7])<=1)    i=acos(y[7]);
	else if(y[7]>1)      i = 0.0;
	else if(y[7]<1)      i = M_PI;
	fprintf(stderr, "i1 = %le \n",i1);
	fprintf(stderr, "i2 = %le \n",i2);
	imu=i1+i2;
	Hsq = G1*G1 + 2.*G1*G2*cos(i) + G2*G2;
	H1 = G1*y[5];
	H2 = G2*y[6];
	spin1h=y[11];
	spin2h=y[14];
	spintot=sqrt(SQR(spin1h)+SQR(y[10])+SQR(y[9])  );
	spintot2=sqrt(SQR(spin2h)+SQR(y[13])+SQR(y[12])  );
	spinDh =  spin1h / (spintot);//spin1h / (spintot * htot);
	spinDh2 = spin2h /spintot2;
	if(fabs(spinDh)<=1)    beta=acos(spinDh);
	else if(spinDh>1)      beta = 0.0;
	else if(spinDh<1)      beta = M_PI;
	if(fabs(spinDh2)<=1)    beta2=acos(spinDh2);
	else if(spinDh2>1)      beta2 = 0.0;
	else if(spinDh2<1)      beta2 = M_PI;
	spin1e=y[9];
	spin1q=y[10];
	spin2e=y[12];
	spin2q=y[13];
	if(fabs(spin1e/(spintot*sin(beta)))<=1)    gamma=acos(spin1e/(spintot*sin(beta)));
	else if(spin1e/(spintot*sin(beta))>1)      gamma = 0.0;
	else if(spin1e/(spintot*sin(beta))<1)      gamma = M_PI;
	if(fabs(spin2e/(spintot2*sin(beta2)))<=1)    gamma2=acos(spin2e/(spintot2*sin(beta2)));
	else if(spin2e/(spintot2*sin(beta2))>1)      gamma2 = 0.0;
	else if(spin2e/(spintot2*sin(beta2))<1)      gamma2 = M_PI;
	R1n = R1;
	R2n = R2;
	//

	/////////////////// calculate new conditions after kick! /////////////////

	//fprintf(stderr, " Are you here? Mid2\n");
	m1prekick = m1;
	m2prekick = m2;
	m3prekick = m3;
	if (!(SSE1)){
		linint(timeSSE,MtSSE,Nlin,x2,&m1postkick);
		linint(timeSSE,logRSSE,Nlin,x2,&R1n);
		linint(timeSSE,typeSSE,Nlin,x1-1e4,&type1);
		linint(timeSSE,typeSSE,Nlin,x2,&type1n);
		R1n = pow(10.,R1n);
	}
	else{
		m1postkick = m1;
		R1n = R1;
		type1 = -1;
		type1n = -1;
	}
	if (!(SSE2)){
		linint(timeSSE2,MtSSE2,Nlin2,x2,&m2postkick);
		linint(timeSSE2,logRSSE2,Nlin2,x2,&R2n);
		linint(timeSSE2,typeSSE2,Nlin2,x1-1e4,&type2);
		linint(timeSSE2,typeSSE2,Nlin2,x2,&type2n);
		R2n = pow(10.,R2n);
	}
	else{
		m2postkick = m2;
		R2n = R2;
		type2 = -1;
		type2n = -1;
	}
	if (!(SSE3)){
		linint(timeSSE3,MtSSE3,Nlin3,x2,&m3postkick);
		linint(timeSSE3,typeSSE3,Nlin3,x1-1e4,&type3);
		linint(timeSSE3,typeSSE3,Nlin3,x2,&type3n);
	}
	else{
		m3postkick = m3;
		type3 = -1;
		type3n = -1;
	}

	fprintf(stderr, "m1prekick = %le, type1 = %le \n",m1prekick,type1);
	fprintf(stderr, "m1postkick = %le, type1n = %le \n",m1postkick,type1n);
	fprintf(stderr, "m2prekick = %le, type2 = %le \n",m2prekick,type2);
	fprintf(stderr, "m2postkick = %le, type2n = %le \n",m2postkick,type2n);	
	fprintf(stderr, "m3prekick = %le, type3 = %le \n",m3prekick,type3);
	fprintf(stderr, "m3postkick = %le, type3n = %le \n",m3postkick,type3n);

	// Case 1: kick in the inner binary
	if ( fabs(m1postkick-m1prekick)>fabs(m3postkick-m3prekick) || fabs(m2postkick-m2prekick)>fabs(m3postkick-m3prekick) || fabs(type1n-type1) > 0. || fabs(type2n-type2) > 0. ){
		   //  printf("%d \t %lf \t",sur,xp[j]);
// 		    printf("%le \t %le \t %le \t %le \t %le \t  %le \t  %le   \t  %le \t  %le \t  %le \t  %le \t  %le \t  %le   \t  %le \t  %le \t  %le \t  %le \t  %le \t  %le \t  %le  \t  %le \t %le \t %le \t %le \t %le \t %le \t %lf \t %lf \t %lf \t %le \t %le \t %le \t \n",e1,e2,g1,g2,a1,i1*180./M_PI,i2*180./M_PI,i*180./M_PI,spin1h,spintot,beta*180./M_PI,vp[1][j]*180/M_PI,spin1e,spin1q,spin2e,spin2q,spin2h,htot,m1,R1,m2,R2,a2,m3,Roche1,R1/(0.462 * pow( m1/m2,1./3.  )),type1,type2,type3,beta2*180./M_PI,gamma*180./M_PI,gamma2*180./M_PI);


		m_beta = (m1postkick+m2postkick)/(m1prekick+m2prekick);

		//fprintf(stderr, "m_beta = %le \n",m_beta);

		// long idum=-33; // Cheyanne Changed here, something wrong with the idum

		///// random mean anomaly translated to eccentric anomaly and true anomaly /////
		fprintf(stderr, " idum1 = %ld \n", idum);

		meanAno1 = (2.*M_PI-0.)*ranc(&seedc)+0.;
		meanAno2 = (2.*M_PI-0.)*ranc(&seedc)+0.;
		// meanAno1 = (2.*M_PI-0.)*ran2(&idum)+0.;
		// meanAno2 = (2.*M_PI-0.)*ran2(&idum)+0.;
		eccAno1 = kepler(e1, meanAno1);
		eccAno2 = kepler(e2, meanAno2);
		trueAno1 = eccAno1 + 2.*atan(sin(eccAno1)*(e1/(1.+sqrt(1.-e1*e1)))/(1.-cos(eccAno1)*(e1/(1.+sqrt(1.-e1*e1)))));//acos((cos(eccAno1)-e1)/(1.-e1*cos(eccAno1)));
		trueAno2 = eccAno2 + 2.*atan(sin(eccAno2)*(e2/(1.+sqrt(1.-e2*e2)))/(1.-cos(eccAno2)*(e2/(1.+sqrt(1.-e2*e2)))));//acos((cos(eccAno2)-e2)/(1.-e2*cos(eccAno2)));
		////////////////////////////////////////////////////////////////////////////////
		fprintf(stderr, " idum2 = %ld \n", idum);


		r1 = a1*(1.-e1*cos(eccAno1));
		r1x = r1*cos(trueAno1);
		r1y = r1*sin(trueAno1);
		r1z = 0.;
		rvec1[1] = r1x;
		rvec1[2] = r1y;
		rvec1[3] = r1z;


		vc = sqrt(k2*(m1prekick+m2prekick)/a1);
		vr = vc*sqrt((1.+e1*cos(eccAno1))/(1.-e1*cos(eccAno1)));
		v1x = -(G1*sin(trueAno1)/(a1*(1.-e1*e1))) * (m1prekick+m2prekick)/(m1prekick*m2prekick);
		v1y = (G1*(e1+cos(trueAno1))/(a1*(1.-e1*e1))) * (m1prekick+m2prekick)/(m1prekick*m2prekick);
		v1z = 0.;
		vvec1[1] = v1x;
		vvec1[2] = v1y;
		vvec1[3] = v1z;


		r3 = a2*(1.-e2*cos(eccAno2));
		r3x = r3*cos(trueAno2);
		r3y = r3*sin(trueAno2);
		r3z = 0.;
		rvec3[1] = r3x;
		rvec3[2] = r3y;
		rvec3[3] = r3z;


		Vc3 = sqrt(k2*(m1prekick+m2prekick+m3prekick)/a2);
		V3 = Vc3*sqrt((1.+e2*cos(eccAno2))/(1.-e2*cos(eccAno2)));
		v3x = -(G2*sin(trueAno2)/(a2*(1.-e2*e2))) * (m1prekick+m2prekick+m3prekick)/((m1prekick+m2prekick)*m3prekick);
		v3y = (G2*(e2+cos(trueAno2))/(a2*(1.-e2*e2))) * (m1prekick+m2prekick+m3prekick)/((m1prekick+m2prekick)*m3prekick);
		v3z = 0.;
		vvec3[1] = v3x;
		vvec3[2] = v3y;
		vvec3[3] = v3z;
		fprintf(stderr, " idum3 = %ld \n", idum);
		if (type1n > 12 || type2n > 12){
			v_ave = 400.*31557600/149597870.7;
		}
		else if ((type1n>=10 && type1n <= 12) || (type2n>=10 && type2n <= 12)){
			v_ave = sqrt(2.)*0.5*31557600/149597870.7;
		}
		else {
			v_ave = -1.;
		}
		v_sig = v_ave/sqrt(2.);
		Pmax = sqrt(2./M_PI)*pow(v_ave,2)*exp(-pow(v_ave/v_sig, 2.)/2.)/pow(v_sig,3);
		v_count = 0;
		vk = 0.; // kick velocity 400 km/sec standard deviation 282.843km/sec (265 km/sec?)
		while ( v_count < 10000 && v_ave > 0.){
			v_test = (v_ave+4.*v_sig - 0.)*ranc(&seedc)+0.;
			// v_test = (v_ave+4.*v_sig - 0.)*ran2(&idum)+0.;
			// fprintf(stderr, " idum5 = %d \n", idum);
			// fprintf(stderr, "vKick1 = %le \n",vk);
			prob_test = Pmax*ranc(&seedc);
			// prob_test = Pmax*ran2(&idum);
			v_prob = sqrt(2./M_PI)*pow(v_test,2)*exp(-pow(v_test/v_sig, 2.)/2.)/pow(v_sig,3);
				// fprintf(stderr, "vKick2 = %le \n",vk);
			if (prob_test <= v_prob){
				// fprintf(stderr, "vKick3 = %le \n",vk);
				vk = v_test;
				v_count = 10000;
			}
			else {
				v_count++;
			}
		}
		// fprintf(stderr, " idum4 = %d \n", idum);
		// Cheyanne changing presciprtion to have SLOW KICKS for Black Holes (Bortolas&Mapelli+19b and Jurado+24 )
		// Cheyanne test here
		fprintf(stderr, "vKick = %le \n",vk);
		double vKick = vk;
		if (type1n == 14){
			vk = vKick * 1.4 / (m1postkick);
			fprintf(stderr, "vKick_BH = %le \n",vk);
			fprintf(stderr, "vKick_beforeBH = %le \n",vKick);

		}
		if (type2n == 14){
			vk = vKick * 1.4 / (m2postkick);
			fprintf(stderr, "vKick_BH = %le \n",vk);
			fprintf(stderr, "vKick_beforeBH = %le \n",vKick);

		}

		//thetak = (2.*M_PI-0.)*ran2(&idum)+0.; // just use vx vy vz for kicks
		//  thetak = M_PI / 2; //Cheyanne
// 		vk = 10.;//Cheyanne
		fprintf(stderr, "vKick = %le \n",vk);
		fprintf(stderr, "vKick_before = %le \n",vKick);
		// fprintf(stderr, "vKick_afterBH = %le \n",vk);
		alphak = (M_PI-0.)*ranc(&seedc)+0.;
		// alphak = (M_PI-0.)*ran2(&idum)+0.;
		uk = vk/vr;
		vk1x = vk*sin(alphak)*cos(thetak);
		vk1y = vk*sin(alphak)*sin(thetak);
		vk1z = vk*cos(alphak);
		vkvec1[1] = vk1x;
		vkvec1[2] = vk1y;
		vkvec1[3] = vk1z;


		Omega1 = 0.;
		Omega2 = M_PI;

		/// rotate vectors
		rvec1r = rotate(rvec1,Omega1,i1,g1);
		rvec3r = rotate(rvec3,Omega2,i2,g2);
		rvec1rm = sqrt(rvec1r[1]*rvec1r[1]+rvec1r[2]*rvec1r[2]+rvec1r[3]*rvec1r[3]);
		rvec3rm = sqrt(rvec3r[1]*rvec3r[1]+rvec3r[2]*rvec3r[2]+rvec3r[3]*rvec3r[3]);
		vvec1r = rotate(vvec1,Omega1,i1,g1);
		vvec3r = rotate(vvec3,Omega2,i2,g2);
		vkvec1r = rotate(vkvec1,Omega1,i1,g1);
		//////////////////


		fprintf(stderr, "m_beta = %le \n",m_beta);
		if( ( 2.*m_beta - (1.+e1*cos(eccAno1))*(1. + uk*uk + 2.*uk*cos(thetak)) ) <= 0. ){
			fprintf(stderr, "   ******************* Inner binary separation !!! *******************\n");
		    fprintf(stderr, "  the time is: %le years \n",x);
		    fprintf(stderr, " Terminating now...\n");
		    sur=6;
		    flgout=1;
		    return;
		}	


		////////// post kick properties

		vvec1rn[1] = vvec1r[1] + vkvec1r[1] ;
		vvec1rn[2] = vvec1r[2] + vkvec1r[2] ;
		vvec1rn[3] = vvec1r[3] + vkvec1r[3] ;

		vvec1rn_m = sqrt(vvec1rn[1]*vvec1rn[1] + vvec1rn[2]*vvec1rn[2] + vvec1rn[3]*vvec1rn[3]) ;

		hpre[1] = rvec1[2]*(vvec1[3]+vkvec1[3]) - rvec1[3]*(vvec1[2]+vkvec1[2]) ;
		hpre[2] = rvec1[3]*(vvec1[1]+vkvec1[1]) - rvec1[1]*(vvec1[3]+vkvec1[3]) ;
		hpre[3] = rvec1[1]*(vvec1[2]+vkvec1[2]) - rvec1[2]*(vvec1[1]+vkvec1[1]) ;

		hpre2 = hpre[1]*hpre[1] + hpre[2]*hpre[2] + hpre[3]*hpre[3] ;

		//a1n = a1*m_beta*(1.-e1*cos(eccAno1))/( 2.*m_beta - (1.+e1*cos(eccAno1))*(1. + uk*uk + 2.*uk*cos(thetak)) );
		a1n = 1./( (2./rvec1rm) - vvec1rn_m*vvec1rn_m/(k2*(m1postkick+m2postkick)) );
		fprintf(stderr, "a1n = %le \n",a1n);

		if( ( 1. - ( hpre2/( a1n*k2*(m1postkick+m2postkick) )) ) < 0. ){
			fprintf(stderr, "   ******************* Inner binary separation !!! *******************\n");
		    fprintf(stderr, "  the time is: %le years \n",x);
		    fprintf(stderr, " Terminating now...\n");
		    sur=6;
		    flgout=1;
		    return;
		}

		e1n = sqrt( 1. - ( hpre2/( a1n*k2*(m1postkick+m2postkick) )) );
		fprintf(stderr, "e1n = %le \n",e1n);
		

		if( fabs(m2postkick-m2prekick) > fabs(m1postkick-m1prekick) ){
			rvec3rn[1] = rvec3r[1] - rvec1r[1]*m1prekick*(m2postkick-m2prekick)/((m2postkick+m1prekick)*(m2prekick+m1prekick));//*(m1prekick/(m1prekick+m2prekick) - m1prekick/(m1prekick+m2postkick));
			rvec3rn[2] = rvec3r[2] - rvec1r[2]*m1prekick*(m2postkick-m2prekick)/((m2postkick+m1prekick)*(m2prekick+m1prekick));//*(m1prekick/(m1prekick+m2prekick) - m1prekick/(m1prekick+m2postkick));
			rvec3rn[3] = rvec3r[2] - rvec1r[2]*m1prekick*(m2postkick-m2prekick)/((m2postkick+m1prekick)*(m2prekick+m1prekick));//*(m1prekick/(m1prekick+m2prekick) - m1prekick/(m1prekick+m2postkick));
		}
		else if( fabs(m2postkick-m2prekick) < fabs(m1postkick-m1prekick) ){
			rvec3rn[1] = rvec3r[1] - rvec1r[1]*m2prekick*(m1prekick-m1postkick)/((m2prekick+m1postkick)*(m2prekick+m1prekick));//*(m1postkick/(m1postkick+m2prekick) - m1prekick/(m1prekick+m2prekick));
			rvec3rn[2] = rvec3r[2] - rvec1r[2]*m2prekick*(m1prekick-m1postkick)/((m2prekick+m1postkick)*(m2prekick+m1prekick));//*(m1postkick/(m1postkick+m2prekick) - m1prekick/(m1prekick+m2prekick));
			rvec3rn[3] = rvec3r[3] - rvec1r[3]*m2prekick*(m1prekick-m1postkick)/((m2prekick+m1postkick)*(m2prekick+m1prekick));//*(m1postkick/(m1postkick+m2prekick) - m1prekick/(m1prekick+m2prekick));
		}
		rvec3rnm = sqrt(rvec3rn[1]*rvec3rn[1]+rvec3rn[2]*rvec3rn[2]+rvec3rn[3]*rvec3rn[3]);
		fprintf(stderr, "rvec3rm = %le \n",rvec3rm);
		fprintf(stderr, "rvec3rnm = %le \n",rvec3rnm);


		if (fabs(m1prekick-m1postkick) > fabs(m2prekick-m2postkick)){
			vvec3rn[1] = vvec3r[1] - vvec1r[1]*m2prekick*(m1prekick-m1postkick)/((m2prekick+m1postkick)*(m2prekick+m1prekick)) - vkvec1r[1]*m1postkick/(m2prekick+m1postkick);
			vvec3rn[2] = vvec3r[2] - vvec1r[2]*m2prekick*(m1prekick-m1postkick)/((m2prekick+m1postkick)*(m2prekick+m1prekick)) - vkvec1r[2]*m1postkick/(m2prekick+m1postkick);
			vvec3rn[3] = vvec3r[3] - vvec1r[3]*m2prekick*(m1prekick-m1postkick)/((m2prekick+m1postkick)*(m2prekick+m1prekick)) - vkvec1r[3]*m1postkick/(m2prekick+m1postkick);
		}
		else{
			vvec3rn[1] = vvec3r[1] - vvec1r[1]*m1prekick*(m2postkick-m2prekick)/((m2postkick+m1prekick)*(m2prekick+m1prekick)) + vkvec1r[1]*m2postkick/(m1prekick+m2postkick);
			vvec3rn[2] = vvec3r[2] - vvec1r[2]*m1prekick*(m2postkick-m2prekick)/((m2postkick+m1prekick)*(m2prekick+m1prekick)) + vkvec1r[2]*m2postkick/(m1prekick+m2postkick);
			vvec3rn[3] = vvec3r[3] - vvec1r[3]*m1prekick*(m2postkick-m2prekick)/((m2postkick+m1prekick)*(m2prekick+m1prekick)) + vkvec1r[3]*m2postkick/(m1prekick+m2postkick);
		}
		vvec3rn_m =	sqrt(vvec3rn[1]*vvec3rn[1] + vvec3rn[2]*vvec3rn[2] + vvec3rn[3]*vvec3rn[3]) ;

		fprintf(stderr, "vvec3rm = %le \n",sqrt(vvec3r[1]*vvec3r[1] + vvec3r[2]*vvec3r[2] + vvec3r[3]*vvec3r[3]));
		fprintf(stderr, "vvec3rn_m = %le \n",vvec3rn_m);

		a2n = 1./ ( (2./rvec3rnm) - (SQR(vvec3rn_m)/(k2*(m1postkick+m2postkick+m3postkick))) ) ;
		fprintf(stderr, "a2n = %le \n",a2n);
		//fprintf(stderr, " Are you here? 2\n");
		if(a2n <= 0.){
			fprintf(stderr, "   ******************* Outer binary separation !!! *******************\n");
		    fprintf(stderr, "  the time is: %le years \n",x);
		    fprintf(stderr, " Terminating now...\n");
		    sur=7;
		    flgout=1;
		    return;		
		}

		r3crossV3n_m = sqrt( SQR(rvec3rn[2]*vvec3rn[3]-rvec3rn[3]*vvec3rn[2]) + SQR(rvec3rn[3]*vvec3rn[1]-rvec3rn[1]*vvec3rn[3]) + SQR(rvec3rn[1]*vvec3rn[2]-rvec3rn[2]*vvec3rn[1]) );

		if(( 1. - (1./(a2n*k2*(m1postkick+m2postkick+m3postkick))) * SQR(r3crossV3n_m) ) < 0.){
			fprintf(stderr, "   ******************* Outer binary separation !!! *******************\n");
		    fprintf(stderr, "  the time is: %le years \n",x);
		    fprintf(stderr, " Terminating now...\n");
		    sur=7;
		    flgout=1;
		    return;		
		}

		e2n = sqrt( 1. - (1./(a2n*k2*(m1postkick+m2postkick+m3postkick))) * SQR(r3crossV3n_m) );
		fprintf(stderr, "e2n = %le \n",e2n);
		
		
		hvec1r[1] = rvec1r[2]*(vvec1r[3]+vkvec1r[3]) - rvec1r[3]*(vvec1r[2]+vkvec1r[2]);
		hvec1r[2] = rvec1r[3]*(vvec1r[1]+vkvec1r[1]) - rvec1r[1]*(vvec1r[3]+vkvec1r[3]);
		hvec1r[3] = rvec1r[1]*(vvec1r[2]+vkvec1r[2]) - rvec1r[2]*(vvec1r[1]+vkvec1r[1]);
		h1n = sqrt( hvec1r[1]*hvec1r[1] + hvec1r[2]*hvec1r[2] + hvec1r[3]*hvec1r[3] );

		hvec3r[1] = rvec3rn[2]*(vvec3rn[3]) - rvec3rn[3]*(vvec3rn[2]);
		hvec3r[2] = rvec3rn[3]*(vvec3rn[1]) - rvec3rn[1]*(vvec3rn[3]);
		hvec3r[3] = rvec3rn[1]*(vvec3rn[2]) - rvec3rn[2]*(vvec3rn[1]);
		h2n = sqrt( hvec3r[1]*hvec3r[1] + hvec3r[2]*hvec3r[2] + hvec3r[3]*hvec3r[3] );


		G1n[1] = hvec1r[1]*(m1postkick*m2postkick)/(m1postkick+m2postkick);
		G1n[2] = hvec1r[2]*(m1postkick*m2postkick)/(m1postkick+m2postkick);
		G1n[3] = hvec1r[3]*(m1postkick*m2postkick)/(m1postkick+m2postkick);

		G2n[1] = hvec3r[1]*(m1postkick+m2postkick)*m3postkick/(m1postkick+m2postkick+m3postkick);
		G2n[2] = hvec3r[2]*(m1postkick+m2postkick)*m3postkick/(m1postkick+m2postkick+m3postkick);
		G2n[3] = hvec3r[3]*(m1postkick+m2postkick)*m3postkick/(m1postkick+m2postkick+m3postkick);

		Gtotn[1] = G1n[1]+G2n[1];
		Gtotn[2] = G1n[2]+G2n[2];
		Gtotn[3] = G1n[3]+G2n[3];

		G1nm = sqrt(G1n[1]*G1n[1] + G1n[2]*G1n[2] + G1n[3]*G1n[3]);
		G2nm = sqrt(G2n[1]*G2n[1] + G2n[2]*G2n[2] + G2n[3]*G2n[3]);
		Gtotnm = sqrt(Gtotn[1]*Gtotn[1] + Gtotn[2]*Gtotn[2] + Gtotn[3]*Gtotn[3]);

		///////////// new inclination

		imun = acos( (Gtotnm*Gtotnm - G1nm*G1nm - G2nm*G2nm)/( 2.*G1nm*G2nm ) );

		Hsqn = G1nm*G1nm + 2.*G1nm*G2nm*cos(imun) + G2nm*G2nm;

		theta1n=(Hsqn-G2nm*G2nm+G1nm*G1nm)/(2.*sqrt(Hsqn)*G1nm);
		theta2n=(Hsqn+G2nm*G2nm-G1nm*G1nm)/(2.*sqrt(Hsqn)*G2nm);

		i1n = acos( (Gtotnm*Gtotnm + G1nm*G1nm - G2nm*G2nm)/( 2.*G1nm*Gtotnm ) );//acos(theta1n);
		i2n = acos( (Gtotnm*Gtotnm - G1nm*G1nm + G2nm*G2nm)/( 2.*Gtotnm*G2nm ) );//acos(theta2n);
		fprintf(stderr, "imun = %le \n",imun);
		fprintf(stderr, "i1n = %le \n",i1n);
		fprintf(stderr, "i2n = %le \n",i2n);

		//////////////////////////

		nvec1r[1] = hvec1r[2]*hvec3r[3]-hvec1r[3]*hvec3r[2];
		nvec1r[2] = hvec1r[3]*hvec3r[1]-hvec1r[1]*hvec3r[3];
		nvec1r[3] = hvec1r[1]*hvec3r[2]-hvec1r[2]*hvec3r[1];

		nvec3r[1] = hvec3r[2]*hvec1r[3]-hvec3r[3]*hvec1r[2];
		nvec3r[2] = hvec3r[3]*hvec1r[1]-hvec3r[1]*hvec1r[3];
		nvec3r[3] = hvec3r[1]*hvec1r[2]-hvec3r[2]*hvec1r[1];

		nvec1rm = sqrt(nvec1r[1]*nvec1r[1] + nvec1r[2]*nvec1r[2] + nvec1r[3]*nvec1r[3]);
		nvec3rm = sqrt(nvec3r[1]*nvec3r[1] + nvec3r[2]*nvec3r[2] + nvec3r[3]*nvec3r[3]);

		if(nvec1r[2] < 0.){
			Omega1n = 2.*M_PI-acos(nvec1r[1]/nvec1rm);
		}
		else if(nvec1r[2] >= 0.){
			Omega1n = acos(nvec1r[1]/nvec1rm);
		}
		if(nvec3r[2] < 0.){
			Omega2n = 2.*M_PI-acos(nvec3r[1]/nvec3rm);
		}
		else if(nvec3r[2] >= 0.){
			Omega2n = acos(nvec3r[1]/nvec3rm);
		}

		//Omega1n = 0.;
		//Omega2n = M_PI;

		fprintf(stderr, "Omega1n = %le \n",Omega1n);
		fprintf(stderr, "Omega2n = %le \n",Omega2n);
		fprintf(stderr, "Omega1n-Omega2n = %le \n", Omega1n-Omega2n);


		///////////// new omegas

		evec1r[1] = (1./(4.*M_PI*M_PI*(m1postkick+m2postkick)))*((vvec1r[2]+vkvec1r[2])*hvec1r[3]-(vvec1r[3]+vkvec1r[3])*hvec1r[2]) - rvec1r[1]/rvec1rm ;
		evec1r[2] = (1./(4.*M_PI*M_PI*(m1postkick+m2postkick)))*((vvec1r[3]+vkvec1r[3])*hvec1r[1]-(vvec1r[1]+vkvec1r[1])*hvec1r[3]) - rvec1r[2]/rvec1rm ;
		evec1r[3] = (1./(4.*M_PI*M_PI*(m1postkick+m2postkick)))*((vvec1r[1]+vkvec1r[1])*hvec1r[2]-(vvec1r[2]+vkvec1r[2])*hvec1r[1]) - rvec1r[3]/rvec1rm ;
		evec1rm = sqrt( evec1r[1]*evec1r[1]+evec1r[2]*evec1r[2]+evec1r[3]*evec1r[3] );

		evec3r[1] = (1./(4.*M_PI*M_PI*(m1postkick+m2postkick+m3postkick)))*((vvec3rn[2])*hvec3r[3]-(vvec3rn[3])*hvec3r[2]) - rvec3rn[1]/rvec3rnm  ;
		evec3r[2] = (1./(4.*M_PI*M_PI*(m1postkick+m2postkick+m3postkick)))*((vvec3rn[3])*hvec3r[1]-(vvec3rn[1])*hvec3r[3]) - rvec3rn[2]/rvec3rnm  ;
		evec3r[3] = (1./(4.*M_PI*M_PI*(m1postkick+m2postkick+m3postkick)))*((vvec3rn[1])*hvec3r[2]-(vvec3rn[2])*hvec3r[1]) - rvec3rn[3]/rvec3rnm  ;
		evec3rm = sqrt( evec3r[1]*evec3r[1]+evec3r[2]*evec3r[2]+evec3r[3]*evec3r[3] );

		h1test[1] = hvec1r[1]*(m1postkick+m2postkick)/(m1postkick*m2postkick);
		h1test[2] = hvec1r[2]*(m1postkick+m2postkick)/(m1postkick*m2postkick);
		h1test[3] = hvec1r[3]*(m1postkick+m2postkick)/(m1postkick*m2postkick);
		h2test[1] = hvec3r[1]*(m1postkick+m2postkick+m3postkick)/((m1postkick+m2postkick)*m3postkick);
		h2test[2] = hvec3r[2]*(m1postkick+m2postkick+m3postkick)/((m1postkick+m2postkick)*m3postkick);
		h2test[3] = hvec3r[3]*(m1postkick+m2postkick+m3postkick)/((m1postkick+m2postkick)*m3postkick);


		//sinomf1n = rvec1r[3]/(rvec1rm*sin(i1n)) ;
		//cosomf1n = ( (rvec1r[1]/rvec1rm) + sin(Omega1n)*sinomf1n*cos(i1n) )/cos(Omega1n);
		//omf1n = asin(sinomf1n);//atan2(cosomf1n,sinomf1n);
		trueAno1n = acos( (((a1n*(1.-e1n*e1n))/rvec1rm)-1.)/e1n );
		if ( isnan(trueAno1n) ) {
			trueAno1n = 0.;
		}
		fprintf(stderr, "nvec1rm = %le \n",nvec1rm);
		fprintf(stderr, "cos(g1n) = %le \n", (evec1r[1]*nvec1r[1]+evec1r[2]*nvec1r[2]+evec1r[3]*nvec1r[3])/(evec1rm*nvec1rm));
		om1n = acos( (evec1r[1]*nvec1r[1]+evec1r[2]*nvec1r[2]+evec1r[3]*nvec1r[3])/(evec1rm*nvec1rm) );//omf1n - trueAno1n;

		fprintf(stderr, "e1n check = %le \n",evec1rm);
		fprintf(stderr, "g1n = %le \n",om1n);

		//sinomf2n = rvec3r[3]/(rvec3rm*sin(i2n)) ;
		//cosomf2n = ( (rvec3r[1]/rvec3rm) + sin(Omega2n)*sinomf2n*cos(i2n) )/cos(Omega2n);
		//omf2n = asin(sinomf2n);//atan2(cosomf2n,sinomf2n);
		//fprintf(stderr, "omf2n = %le \n",omf2n);
		trueAno2n = acos( (((a2n*(1.-e2n*e2n))/rvec3rnm)-1.)/e2n );
		if ( isnan(trueAno2n) ) {
			trueAno2n = 0.;
		}
		//fprintf(stderr, "rvec3rm = %le \n",rvec3rm);
		//fprintf(stderr, "sinomf2n = %le \n", sinomf2n);
		fprintf(stderr, "nvec3rm = %le \n",nvec3rm);
		fprintf(stderr, "cos(g2n) = %le \n", (evec3r[1]*nvec3r[1]+evec3r[2]*nvec3r[2]+evec3r[3]*nvec3r[3])/(evec3rm*nvec3rm));
		om2n = acos( (evec3r[1]*nvec3r[1]+evec3r[2]*nvec3r[2]+evec3r[3]*nvec3r[3])/(evec3rm*nvec3rm) );//omf2n - trueAno2n;
		fprintf(stderr, "e2n check = %le \n",evec3rm);
		fprintf(stderr, "g2n = %le \n",om2n);

		//////////////////////////////////////////////////////////////////////////

		Ztot_t = (om1n-g1) + (Omega1n-Omega1)*cos(i1);
		Ytot_t = -(i1n-i1) * sin(g1) + (Omega1n-Omega1) * cos(g1) * sin(i1);
		Xtot_t = (i1n-i1) * cos(g1) +  (Omega1n-Omega1) * sin(g1) * sin(i1);

		spin1=sqrt(spin1e*spin1e+spin1q*spin1q+spin1h*spin1h);
		spin2=sqrt(spin2e*spin2e+spin2q*spin2q+spin2h*spin2h);

// 		fprintf(stderr, " Are you here? 4\n"); 
// 		fprintf(stderr, "spin1 = %le \n",spin1);
// 		fprintf(stderr, "(x2-x1) = %le \n",(x2-x1));
// 		fprintf(stderr, "spin1e = %le \n",spin1e);
// 		fprintf(stderr, "dspintot1dt = %le \n",dspintot1dt);
// 		fprintf(stderr, "Ztot_t = %le \n",Ztot_t);
// 		fprintf(stderr, "spin1q = %le \n",spin1q);
// 		fprintf(stderr, "Ytot_t = %le \n",Ytot_t);
// 		fprintf(stderr, "spin1h = %le \n",spin1h);
// 		fprintf(stderr, "dspin1edt = %le \n",dspin1edt);

		
		if (!(SSE1)){
		 	dspintot1dt = dspindt(x1,spin1);
// 		 	fprintf(stderr, "dspintot1dt = %le \n",dspintot1dt);
// 		 	fprintf(stderr, "x1 = %le \n",x1);
// 		 	fprintf(stderr, "spin1 = %le \n",spin1);
			dspintot1dt = 0.; // Cheyanne Changed
		 	dspin1edt += (x2-x1) * spin1e * dspintot1dt/(spin1)              +Ztot_t *spin1q - Ytot_t * spin1h;
			dspin1qdt += (x2-x1) * spin1q * dspintot1dt/(spin1)  -Ztot_t * spin1e      + Xtot_t * spin1h ;
			dspin1hdt += (x2-x1) * spin1h * dspintot1dt/(spin1) +Ytot_t * spin1e -Xtot_t * spin1q;
			// This works well, SSE already takes structure changes, magnetic breaking, etc. into account, already tested it.
		}
// 		fprintf(stderr, "dspin1edt = %le \n",dspin1edt);
// 				fprintf(stderr, "spin1h = %le \n",spin1h);


		if (!(SSE2)){
		 	dspintot2dt = dspindt2(x1,spin2);
		 	dspintot2dt = 0.; //Cheyanne Changed
		 	dspin2edt += (x2-x1) * spin2e * dspintot2dt/(spin2)              +Ztot_t *spin2q - Ytot_t * spin2h;
			dspin2qdt += (x2-x1) * spin2q * dspintot2dt/(spin2)  -Ztot_t * spin2e      + Xtot_t * spin2h ;
			dspin2hdt += (x2-x1) * spin2h * dspintot2dt/(spin2) +Ytot_t * spin2e -Xtot_t * spin2q;
			// This works well, SSE already takes structure changes, magnetic breaking, etc. into account, already tested it.
		}

	}

	// Case 2: SN in the outer companion
	else if ( (fabs(m1postkick-m1prekick)<fabs(m3postkick-m3prekick) && fabs(m2postkick-m2prekick)<fabs(m3postkick-m3prekick)) || fabs(type3n-type3) > 0. ){
		
		///// random mean anomaly translated to eccentric anomaly and true anomaly /////
		meanAno1 = (2.*M_PI-0.)*ranc(&seedc)+0.;
		meanAno2 = (2.*M_PI-0.)*ranc(&seedc)+0.;
		// meanAno1 = (2.*M_PI-0.)*ran2(&idum)+0.;
		// meanAno2 = (2.*M_PI-0.)*ran2(&idum)+0.;
		eccAno1 = kepler(e1, meanAno1);
		eccAno2 = kepler(e2, meanAno2);
		trueAno1 = eccAno1 + 2.*atan(sin(eccAno1)*(e1/(1.+sqrt(1.-e1*e1)))/(1.-cos(eccAno1)*(e1/(1.+sqrt(1.-e1*e1)))));//acos((cos(eccAno1)-e1)/(1.-e1*cos(eccAno1)));
		trueAno2 = eccAno2 + 2.*atan(sin(eccAno2)*(e2/(1.+sqrt(1.-e2*e2)))/(1.-cos(eccAno2)*(e2/(1.+sqrt(1.-e2*e2)))));//acos((cos(eccAno2)-e2)/(1.-e2*cos(eccAno2)));
		////////////////////////////////////////////////////////////////////////////////

		r1 = a1*(1.-e1*cos(eccAno1));
		r1x = r1*cos(trueAno1);
		r1y = r1*sin(trueAno1);
		r1z = 0.;
		rvec1[1] = r1x;
		rvec1[2] = r1y;
		rvec1[3] = r1z;

		vc = sqrt(k2*(m1prekick+m2prekick)/a1);
		vr = vc*sqrt((1.+e1*cos(eccAno1))/(1.-e1*cos(eccAno1)));
		v1x = -(G1*sin(trueAno1)/(a1*(1.-e1*e1))) * (m1prekick+m2prekick)/(m1prekick*m2prekick);
		v1y = (G1*(e1+cos(trueAno1))/(a1*(1.-e1*e1))) * (m1prekick+m2prekick)/(m1prekick*m2prekick);
		v1z = 0.;
		vvec1[1] = v1x;
		vvec1[2] = v1y;
		vvec1[3] = v1z;

		r3 = a2*(1.-e2*cos(eccAno2));
		r3x = r3*cos(trueAno2);
		r3y = r3*sin(trueAno2);
		r3z = 0.;
		rvec3[1] = r3x;
		rvec3[2] = r3y;
		rvec3[3] = r3z;

		Vc3 = sqrt(k2*(m1prekick+m2prekick+m3prekick)/a2);
		V3 = Vc3*sqrt((1.+e2*cos(eccAno2))/(1.-e2*cos(eccAno2)));
		v3x = -(G2*sin(trueAno2)/(a2*(1.-e2*e2))) * (m1prekick+m2prekick+m3prekick)/((m1prekick+m2prekick)*m3prekick);
		v3y = (G2*(e2+cos(trueAno2))/(a2*(1.-e2*e2))) * (m1prekick+m2prekick+m3prekick)/((m1prekick+m2prekick)*m3prekick);
		v3z = 0.;
		vvec3[1] = v3x;
		vvec3[2] = v3y;
		vvec3[3] = v3z;

		if (type3n > 12){
			v_ave = 400.*31557600/149597870.7;
		}
		else if (type3n>=10 && type3n <= 12){
			v_ave = 0.5*31557600/149597870.7;
		}
		else {
			v_ave = -1.;
		}
		v_sig = v_ave/sqrt(2.);
		Pmax = sqrt(2./M_PI)*pow(v_ave,2)*exp(-pow(v_ave/v_sig, 2.)/2.)/pow(v_sig,3);
		v_count = 0;
		vk = 0.; // kick velocity 400 km/sec standard deviation 282.843km/sec (265 km/sec?)
		while ( v_count < 10000 && v_ave > 0.){
			v_test = (v_ave+4.*v_sig - 0.)*ranc(&seedc)+0.;
			prob_test = Pmax*ranc(&seedc);
			// v_test = (v_ave+4.*v_sig - 0.)*ran2(&idum)+0.;
			// prob_test = Pmax*ran2(&idum);
			v_prob = sqrt(2./M_PI)*pow(v_test,2)*exp(-pow(v_test/v_sig, 2.)/2.)/pow(v_sig,3);
			if (prob_test <= v_prob){
				vk = v_test;
				v_count = 10000;
			}
			else {
				v_count++;
			}
		}

		// Cheyanne changing presciprtion to have SLOW KICKS for Black Holes (Bortolas&Mapelli+19b and Jurado+24 )
		double vKick = vk;
		if (type3n == 14){
			vk = vKick * 1.4 / (m1postkick);
		}

		thetak = (2.*M_PI-0.)*ranc(&seedc)+0.; // just use vx vy vz for kicks
		alphak = (M_PI-0.)*ranc(&seedc)+0.;
		// thetak = (2.*M_PI-0.)*ran2(&idum)+0.; // just use vx vy vz for kicks
		// alphak = (M_PI-0.)*ran2(&idum)+0.;
		uk = vk/vr;
		vk1x = vk*sin(alphak)*cos(thetak);
		vk1y = vk*sin(alphak)*sin(thetak);
		vk1z = vk*cos(alphak);
		vkvec1[1] = vk1x;
		vkvec1[2] = vk1y;
		vkvec1[3] = vk1z;

		Omega1 = 0.;
		Omega2 = M_PI;

		/// rotate vectors
		rvec1r = rotate(rvec1,Omega1,i1,g1);
		rvec3r = rotate(rvec3,Omega2,i2,g2);
		rvec1rm = sqrt(rvec1r[1]*rvec1r[1]+rvec1r[2]*rvec1r[2]+rvec1r[3]*rvec1r[3]);
		rvec3rm = sqrt(rvec3r[1]*rvec3r[1]+rvec3r[2]*rvec3r[2]+rvec3r[3]*rvec3r[3]);
		vvec1r = rotate(vvec1,Omega1,i1,g1);
		vvec3r = rotate(vvec3,Omega2,i2,g2);
		vkvec1r = rotate(vkvec1,Omega2,i2,g2); // kick now in the outer companion
		//////////////////

		////////// post kick properties

		vvec1rn[1] = vvec1r[1] ;
		vvec1rn[2] = vvec1r[2] ;
		vvec1rn[3] = vvec1r[3] ;

		vvec1rn_m = sqrt(vvec1rn[1]*vvec1rn[1] + vvec1rn[2]*vvec1rn[2] + vvec1rn[3]*vvec1rn[3]) ;

		hpre[1] = rvec1[2]*(vvec1[3]) - rvec1[3]*(vvec1[2]) ;
		hpre[2] = rvec1[3]*(vvec1[1]) - rvec1[1]*(vvec1[3]) ;
		hpre[3] = rvec1[1]*(vvec1[2]) - rvec1[2]*(vvec1[1]) ;

		hpre2 = hpre[1]*hpre[1] + hpre[2]*hpre[2] + hpre[3]*hpre[3] ;

		//a1n = a1*m_beta*(1.-e1*cos(eccAno1))/( 2.*m_beta - (1.+e1*cos(eccAno1))*(1. + uk*uk + 2.*uk*cos(thetak)) );
		a1n = 1./( (2./rvec1rm) - vvec1rn_m*vvec1rn_m/(k2*(m1postkick+m2postkick)) );
		fprintf(stderr, "a1n = %le \n",a1n);

		if( ( 1. - ( hpre2/( a1n*k2*(m1postkick+m2postkick) )) ) < 0. ){
			fprintf(stderr, "   ******************* Inner binary separation !!! *******************\n");
		    fprintf(stderr, "  the time is: %le years \n",x);
		    fprintf(stderr, " Terminating now...\n");
		    sur=6;
		    flgout=1;
		    return;
		}

		e1n = sqrt( 1. - ( hpre2/( a1n*k2*(m1postkick+m2postkick) )) );
		fprintf(stderr, "e1n = %le \n",e1n);


		rvec3rn[1] = rvec3r[1];
		rvec3rn[2] = rvec3r[2];
		rvec3rn[3] = rvec3r[2];

		rvec3rnm = sqrt(rvec3rn[1]*rvec3rn[1]+rvec3rn[2]*rvec3rn[2]+rvec3rn[3]*rvec3rn[3]);

		vvec3rn[1] = vvec3r[1] + vkvec1r[1];
		vvec3rn[2] = vvec3r[2] + vkvec1r[2];
		vvec3rn[3] = vvec3r[3] + vkvec1r[3];

		vvec3rn_m =	sqrt(vvec3rn[1]*vvec3rn[1] + vvec3rn[2]*vvec3rn[2] + vvec3rn[3]*vvec3rn[3]) ;

		fprintf(stderr, "vvec3rm = %le \n",sqrt(vvec3r[1]*vvec3r[1] + vvec3r[2]*vvec3r[2] + vvec3r[3]*vvec3r[3]));
		fprintf(stderr, "vvec3rn_m = %le \n",vvec3rn_m);

		a2n = 1./ ( (2./rvec3rnm) - (SQR(vvec3rn_m)/(k2*(m1postkick+m2postkick+m3postkick))) ) ;
		fprintf(stderr, "a2n = %le \n",a2n);
		//fprintf(stderr, " Are you here? 2\n");
		if(a2n <= 0.){
			fprintf(stderr, "   ******************* Outer binary separation !!! *******************\n");
		    fprintf(stderr, "  the time is: %le years \n",x);
		    fprintf(stderr, " Terminating now...\n");
		    sur=7;
		    flgout=1;
		    return;		
		}

		r3crossV3n_m = sqrt( SQR(rvec3rn[2]*vvec3rn[3]-rvec3rn[3]*vvec3rn[2]) + SQR(rvec3rn[3]*vvec3rn[1]-rvec3rn[1]*vvec3rn[3]) + SQR(rvec3rn[1]*vvec3rn[2]-rvec3rn[2]*vvec3rn[1]) );

		if(( 1. - (1./(a2n*k2*(m1postkick+m2postkick+m3postkick))) * SQR(r3crossV3n_m) ) < 0.){
			fprintf(stderr, "   ******************* Outer binary separation !!! *******************\n");
		    fprintf(stderr, "  the time is: %le years \n",x);
		    fprintf(stderr, " Terminating now...\n");
		    sur=7;
		    flgout=1;
		    return;		
		}

		e2n = sqrt( 1. - (1./(a2n*k2*(m1postkick+m2postkick+m3postkick))) * SQR(r3crossV3n_m) );
		fprintf(stderr, "e2n = %le \n",e2n);
		
		
		hvec1r[1] = rvec1r[2]*(vvec1r[3]) - rvec1r[3]*(vvec1r[2]);
		hvec1r[2] = rvec1r[3]*(vvec1r[1]) - rvec1r[1]*(vvec1r[3]);
		hvec1r[3] = rvec1r[1]*(vvec1r[2]) - rvec1r[2]*(vvec1r[1]);
		h1n = sqrt( hvec1r[1]*hvec1r[1] + hvec1r[2]*hvec1r[2] + hvec1r[3]*hvec1r[3] );

		hvec3r[1] = rvec3rn[2]*(vvec3rn[3]) - rvec3rn[3]*(vvec3rn[2]);
		hvec3r[2] = rvec3rn[3]*(vvec3rn[1]) - rvec3rn[1]*(vvec3rn[3]);
		hvec3r[3] = rvec3rn[1]*(vvec3rn[2]) - rvec3rn[2]*(vvec3rn[1]);
		h2n = sqrt( hvec3r[1]*hvec3r[1] + hvec3r[2]*hvec3r[2] + hvec3r[3]*hvec3r[3] );


		G1n[1] = hvec1r[1]*(m1postkick*m2postkick)/(m1postkick+m2postkick);
		G1n[2] = hvec1r[2]*(m1postkick*m2postkick)/(m1postkick+m2postkick);
		G1n[3] = hvec1r[3]*(m1postkick*m2postkick)/(m1postkick+m2postkick);

		G2n[1] = hvec3r[1]*(m1postkick+m2postkick)*m3postkick/(m1postkick+m2postkick+m3postkick);
		G2n[2] = hvec3r[2]*(m1postkick+m2postkick)*m3postkick/(m1postkick+m2postkick+m3postkick);
		G2n[3] = hvec3r[3]*(m1postkick+m2postkick)*m3postkick/(m1postkick+m2postkick+m3postkick);

		Gtotn[1] = G1n[1]+G2n[1];
		Gtotn[2] = G1n[2]+G2n[2];
		Gtotn[3] = G1n[3]+G2n[3];

		G1nm = sqrt(G1n[1]*G1n[1] + G1n[2]*G1n[2] + G1n[3]*G1n[3]);
		G2nm = sqrt(G2n[1]*G2n[1] + G2n[2]*G2n[2] + G2n[3]*G2n[3]);
		Gtotnm = sqrt(Gtotn[1]*Gtotn[1] + Gtotn[2]*Gtotn[2] + Gtotn[3]*Gtotn[3]);

		///////////// new inclination

		imun = acos( (Gtotnm*Gtotnm - G1nm*G1nm - G2nm*G2nm)/( 2.*G1nm*G2nm ) );

		Hsqn = G1nm*G1nm + 2.*G1nm*G2nm*cos(imun) + G2nm*G2nm;

		theta1n=(Hsqn-G2nm*G2nm+G1nm*G1nm)/(2.*sqrt(Hsqn)*G1nm);
		theta2n=(Hsqn+G2nm*G2nm-G1nm*G1nm)/(2.*sqrt(Hsqn)*G2nm);

		i1n = acos( (Gtotnm*Gtotnm + G1nm*G1nm - G2nm*G2nm)/( 2.*G1nm*Gtotnm ) );//acos(theta1n);
		i2n = acos( (Gtotnm*Gtotnm - G1nm*G1nm + G2nm*G2nm)/( 2.*Gtotnm*G2nm ) );//acos(theta2n);
		fprintf(stderr, "imun = %le \n",imun);
		fprintf(stderr, "i1n = %le \n",i1n);
		fprintf(stderr, "i2n = %le \n",i2n);

		//////////////////////////

		nvec1r[1] = hvec1r[2]*hvec3r[3]-hvec1r[3]*hvec3r[2];
		nvec1r[2] = hvec1r[3]*hvec3r[1]-hvec1r[1]*hvec3r[3];
		nvec1r[3] = hvec1r[1]*hvec3r[2]-hvec1r[2]*hvec3r[1];

		nvec3r[1] = hvec3r[2]*hvec1r[3]-hvec3r[3]*hvec1r[2];
		nvec3r[2] = hvec3r[3]*hvec1r[1]-hvec3r[1]*hvec1r[3];
		nvec3r[3] = hvec3r[1]*hvec1r[2]-hvec3r[2]*hvec1r[1];

		nvec1rm = sqrt(nvec1r[1]*nvec1r[1] + nvec1r[2]*nvec1r[2] + nvec1r[3]*nvec1r[3]);
		nvec3rm = sqrt(nvec3r[1]*nvec3r[1] + nvec3r[2]*nvec3r[2] + nvec3r[3]*nvec3r[3]);

		if(nvec1r[2] < 0.){
			Omega1n = 2.*M_PI-acos(nvec1r[1]/nvec1rm);
		}
		else if(nvec1r[2] >= 0.){
			Omega1n = acos(nvec1r[1]/nvec1rm);
		}
		if(nvec3r[2] < 0.){
			Omega2n = 2.*M_PI-acos(nvec3r[1]/nvec3rm);
		}
		else if(nvec3r[2] >= 0.){
			Omega2n = acos(nvec3r[1]/nvec3rm);
		}

		//Omega1n = 0.;
		//Omega2n = M_PI;

		fprintf(stderr, "Omega1n = %le \n",Omega1n);
		fprintf(stderr, "Omega2n = %le \n",Omega2n);
		fprintf(stderr, "Omega1n-Omega2n = %le \n", Omega1n-Omega2n);

		///////////// new omegas

		evec1r[1] = (1./(4.*M_PI*M_PI*(m1postkick+m2postkick)))*((vvec1r[2])*hvec1r[3]-(vvec1r[3])*hvec1r[2]) - rvec1r[1]/rvec1rm ;
		evec1r[2] = (1./(4.*M_PI*M_PI*(m1postkick+m2postkick)))*((vvec1r[3])*hvec1r[1]-(vvec1r[1])*hvec1r[3]) - rvec1r[2]/rvec1rm ;
		evec1r[3] = (1./(4.*M_PI*M_PI*(m1postkick+m2postkick)))*((vvec1r[1])*hvec1r[2]-(vvec1r[2])*hvec1r[1]) - rvec1r[3]/rvec1rm ;
		evec1rm = sqrt( evec1r[1]*evec1r[1]+evec1r[2]*evec1r[2]+evec1r[3]*evec1r[3] );

		evec3r[1] = (1./(4.*M_PI*M_PI*(m1postkick+m2postkick+m3postkick)))*((vvec3rn[2])*hvec3r[3]-(vvec3rn[3])*hvec3r[2]) - rvec3rn[1]/rvec3rnm  ;
		evec3r[2] = (1./(4.*M_PI*M_PI*(m1postkick+m2postkick+m3postkick)))*((vvec3rn[3])*hvec3r[1]-(vvec3rn[1])*hvec3r[3]) - rvec3rn[2]/rvec3rnm  ;
		evec3r[3] = (1./(4.*M_PI*M_PI*(m1postkick+m2postkick+m3postkick)))*((vvec3rn[1])*hvec3r[2]-(vvec3rn[2])*hvec3r[1]) - rvec3rn[3]/rvec3rnm  ;
		evec3rm = sqrt( evec3r[1]*evec3r[1]+evec3r[2]*evec3r[2]+evec3r[3]*evec3r[3] );

		h1test[1] = hvec1r[1]*(m1postkick+m2postkick)/(m1postkick*m2postkick);
		h1test[2] = hvec1r[2]*(m1postkick+m2postkick)/(m1postkick*m2postkick);
		h1test[3] = hvec1r[3]*(m1postkick+m2postkick)/(m1postkick*m2postkick);
		h2test[1] = hvec3r[1]*(m1postkick+m2postkick+m3postkick)/((m1postkick+m2postkick)*m3postkick);
		h2test[2] = hvec3r[2]*(m1postkick+m2postkick+m3postkick)/((m1postkick+m2postkick)*m3postkick);
		h2test[3] = hvec3r[3]*(m1postkick+m2postkick+m3postkick)/((m1postkick+m2postkick)*m3postkick);


		//sinomf1n = rvec1r[3]/(rvec1rm*sin(i1n)) ;
		//cosomf1n = ( (rvec1r[1]/rvec1rm) + sin(Omega1n)*sinomf1n*cos(i1n) )/cos(Omega1n);
		//omf1n = asin(sinomf1n);//atan2(cosomf1n,sinomf1n);
		trueAno1n = acos( (((a1n*(1.-e1n*e1n))/rvec1rm)-1.)/e1n );
		if ( isnan(trueAno1n) ) {
			trueAno1n = 0.;
		}
		fprintf(stderr, "nvec1rm = %le \n",nvec1rm);
		fprintf(stderr, "cos(g1n) = %le \n", (evec1r[1]*nvec1r[1]+evec1r[2]*nvec1r[2]+evec1r[3]*nvec1r[3])/(evec1rm*nvec1rm));
		om1n = acos( (evec1r[1]*nvec1r[1]+evec1r[2]*nvec1r[2]+evec1r[3]*nvec1r[3])/(evec1rm*nvec1rm) );//omf1n - trueAno1n;

		fprintf(stderr, "e1n check = %le \n",evec1rm);
		fprintf(stderr, "g1n = %le \n",om1n);

		//sinomf2n = rvec3r[3]/(rvec3rm*sin(i2n)) ;
		//cosomf2n = ( (rvec3r[1]/rvec3rm) + sin(Omega2n)*sinomf2n*cos(i2n) )/cos(Omega2n);
		//omf2n = asin(sinomf2n);//atan2(cosomf2n,sinomf2n);
		//fprintf(stderr, "omf2n = %le \n",omf2n);
		trueAno2n = acos( (((a2n*(1.-e2n*e2n))/rvec3rnm)-1.)/e2n );
		if ( isnan(trueAno2n) ) {
			trueAno2n = 0.;
		}
		//fprintf(stderr, "rvec3rm = %le \n",rvec3rm);
		//fprintf(stderr, "sinomf2n = %le \n", sinomf2n);
		fprintf(stderr, "nvec3rm = %le \n",nvec3rm);
		fprintf(stderr, "cos(g2n) = %le \n", (evec3r[1]*nvec3r[1]+evec3r[2]*nvec3r[2]+evec3r[3]*nvec3r[3])/(evec3rm*nvec3rm));
		om2n = acos( (evec3r[1]*nvec3r[1]+evec3r[2]*nvec3r[2]+evec3r[3]*nvec3r[3])/(evec3rm*nvec3rm) );//omf2n - trueAno2n;
		fprintf(stderr, "e2n check = %le \n",evec3rm);
		fprintf(stderr, "g2n = %le \n",om2n);

		//////////////////////////////////////////////////////////////////////////

		Ztot_t = (om1n-g1) + (Omega1n-Omega1)*cos(i1);
		Ytot_t = -(i1n-i1) * sin(g1) + (Omega1n-Omega1) * cos(g1) * sin(i1);
		Xtot_t = (i1n-i1) * cos(g1) +  (Omega1n-Omega1) * sin(g1) * sin(i1);

		spin1=sqrt(spin1e*spin1e+spin1q*spin1q+spin1h*spin1h);
		spin2=sqrt(spin2e*spin2e+spin2q*spin2q+spin2h*spin2h);

		//fprintf(stderr, " Are you here? 4\n");

		if (!(SSE1)){
		 	dspintot1dt = dspindt(x1,spin1);
		 	dspintot1dt = 0.; // Cheyanne Changed

		 	dspin1edt +=  (spin1e * dspintot1dt/(spin1))              +Ztot_t *spin1q - Ytot_t * spin1h;
			dspin1qdt +=  (spin1q * dspintot1dt/(spin1))  -Ztot_t * spin1e      + Xtot_t * spin1h ;
			dspin1hdt +=  (spin1h * dspintot1dt/(spin1)) +Ytot_t * spin1e -Xtot_t * spin1q;
			// This works well, SSE already takes structure changes, magnetic breaking, etc. into account, already tested it.
		}

		if (!(SSE2)){
		 	dspintot2dt = dspindt2(x1,spin2);
		 	dspintot2dt = 0.; // Cheyanne Changed

		 	dspin2edt +=  (spin2e * dspintot2dt/(spin2))              +Ztot_t *spin2q - Ytot_t * spin2h;
			dspin2qdt +=  (spin2q * dspintot2dt/(spin2))  -Ztot_t * spin2e      + Xtot_t * spin2h ;
			dspin2hdt +=  (spin2h * dspintot2dt/(spin2)) +Ytot_t * spin2e -Xtot_t * spin2q;
			// This works well, SSE already takes structure changes, magnetic breaking, etc. into account, already tested it.
		}

	}

		//////////////////////////////////////////////////////////////////////////

	for(j=1;j<=k_f;j++) {

		yp[1][j] = e1n*sin(om1n);
		yp[2][j] = e1n*cos(om1n);
		yp[3][j] = e2n*sin(om2n);
		yp[4][j] = e2n*cos(om2n);
		yp[5][j] = cos(i1n);//theta1;
		yp[6][j] = cos(i2n);//theta2;
		yp[7][j] = cos(imun);//theta;
		yp[8][j] = h1n; 
		yp[9][j] = spin1e+ (x2-x1) * dspin1edt;
		yp[10][j] = spin1q+ (x2-x1) * dspin1qdt;
		yp[11][j] = spin1h+ (x2-x1) * dspin1hdt;
		yp[12][j] = spin2e+ (x2-x1) * dspin2edt;
		yp[13][j] = spin2q+ (x2-x1) * dspin2qdt;
		yp[14][j] = spin2h+ (x2-x1) * dspin2hdt;
		yp[15][j] = R1n;
		yp[16][j] = m1postkick;
		yp[17][j] = G1nm;
		yp[18][j] = G2nm;
		yp[19][j] = R2n;
		yp[20][j] = m2postkick;
		yp[21][j] = m3postkick;

		xp[j] = x2;
	
	}

	//fprintf(stderr, " Are you here? 5\n");

	sur=1;
	return;
	
}
