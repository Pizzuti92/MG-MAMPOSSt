       common /params/rinfinity,rlow,rup,rc,al,rs,cbe,r200g,Omegam,wr2,
     &     xmin,v200,h0,screen,screeg,fscren,Scr,smingrid,Rx,rst,r200t,
     &     rlowin,rupin,r200,r200min,rsg,texpo,timar,tkappa,zeb,Olam,wx,
     &     cbeg,rcut,vainp,za,rv,dang,rcg,tmmin,tmassg,tmingrid,Aa,Bb,
     &     tstrnz,text,tmass,hone,honeg,hmin,tmlow,tmup,blow,bup,rcup,
     &     cmean,ahm,bhm,aQ,scrlow,scrup,r2low,r2up,rslow,rsup,rclow,wr,
     &     rtbcg,va,teps(11),cbe0,cbe0g,cb0low,cb0up,rjaf,xmstar,
     &     xlumbcg,rabcg,rjalow,rjaup,rjafg,xmalow,xmaup,xmstarg,xscCH,
     &     dA3,dA3g,dA3low,dA3up,xsBCG,ax,alimi,eim,rsgas,rho0gas,rst1,
     &     srhoga,srsga,rhog1,rsga1,rstar,rhostar,srhost,srstar,rhost1,
     &     rbetag,rbeta,rbetaup,rbetalow,rbmin,rbmingrid,tjnew,sjnew,
     &     sjold,tjold,nlens,nmcmc,
     &     nrbeta,kmody,ipriorGauss,ifreeBeta,ipriorBeta,ipriorBeta0,
     &     ntmass,nt1,nt2,kkurt,kbsp,kaml,klfm,kdata,klcdm,kmfl,nr200,   
     &     nscr,kgas,kmp,kbcg,kani,nb2,nhone1,nhone2,Nsample,nexpo,kfs2,
     &     nhs,ipar(11),njaf,nxmas,nbs,nhone,knfit,nrs,nrc,kintd,kbdt,
     &     kbary,kopt,kpro,kanbcg,ncutof,kscr,kintrv,krunits,kdbcg,nA3,
     &     kalpha,naddlens, nLogP, kprmas, noPrior,
     &     kLogScl,nweigh,nlcol,klcol(20),kxmfile
c     second component of the gas (kalpha=2)
       common /gas2/rho0gas2,rsgas2,srhoga2,srsga2,rhog2,rsga2,
     &     betag1,betag2
c     kind of prior: 2 Gaussian, -1 flat in the variable of the random
c     walk, 0 flat in the parameter. kgall=1 if they are all Gaussian
       common /pritype/pjac,kprt(11),kgall
