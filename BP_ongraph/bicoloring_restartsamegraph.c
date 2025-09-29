/* by FRT */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define K 5
#define EPS 1e-5
#define Y 2

#define FNORM   (2.3283064365e-10)
#define RANDOM  ((ira[ip++] = ira[ip1++] + ira[ip2++]) ^ ira[ip3++])
#define FRANDOM (FNORM * RANDOM)
#define pm1 ((FRANDOM > 0.5) ? 1 : -1)
#define sign(x) ((x) > 0 ? 1 : -1)
#define max(a,b) ((a) > (b) ? (a) : (b))

typedef struct {
  double prob[1<<Y];
} marg;

struct clause {
  int var[K];
  marg eta[K];
  marg* pEtaHat[K];
} *c;

struct var {
  int deg, *cl;
  marg *etaHat, **pEta, marg;
  double diff;
} *v;

int N, M, numOnesIn[1<<Y];
unsigned int mask = (1<<Y)-1;
double damp, w[Y+1], gg;

/* variabili globali per il generatore random */
unsigned myrand, ira[256];
unsigned char ip, ip1, ip2, ip3;

unsigned randForInit(void) {
  unsigned long long y;
  
  y = myrand * 16807LL;
  myrand = (y & 0x7fffffff) + (y >> 31);
  if (myrand & 0x80000000) {
    myrand = (myrand & 0x7fffffff) + 1;
  }
  return myrand;
}

void initRandom(void) {
  int i;
  
  ip = 128;    
  ip1 = ip - 24;    
  ip2 = ip - 55;    
  ip3 = ip - 61;
  
  for (i = ip3; i < ip; i++) {
    ira[i] = randForInit();
  }
}

float gaussRan(void) {
  static int iset = 0;
  static float gset;
  float fac, rsq, v1, v2;
  
  if (iset == 0) {
    do {
      v1 = 2.0 * FRANDOM - 1.0;
      v2 = 2.0 * FRANDOM - 1.0;
      rsq = v1 * v1 + v2 * v2;
    } while (rsq >= 1.0 || rsq == 0.0);
    fac = sqrt(-2.0 * log(rsq) / rsq);
    gset = v1 * fac;
    iset = 1;
    return v2 * fac;
  } else {
    iset = 0;
    return gset;
  }
}

void error(char *string) {
  fprintf(stderr, "ERROR: %s\n", string);
  exit(EXIT_FAILURE);
}

void initNumOnes(void) {
  unsigned int i, tmp;
  int sum;

  for (i = 0; i < (1<<Y); i++) {
    tmp = i;
    sum = 0;
    while (tmp) {
      sum += tmp & (unsigned int)1;
      tmp >>= 1;
    }
    numOnesIn[i] = sum;
    //printf("# numOnesIn[ %u ] = %i\n", i, sum);
  }
}

void initGraph(void) {
  int i,j, k, flag;
  struct var *pv;
  struct clause *pc;

  v = (struct var *)calloc(N, sizeof(struct var));
  c = (struct clause *)calloc(M, sizeof(struct clause));
  
  for (i = 0; i < N; i++)
    v[i].deg = 0;
  for (i = 0; i < M; i++) {
    c[i].var[0] = (int)(FRANDOM * N);
    for (j = 1; j < K; j++)
      do {
	c[i].var[j] = (int)(FRANDOM * N);
	flag = 0;
	for (k = 0; k < j; k++)
	  if (c[i].var[k] == c[i].var[j]) flag = 1;
      } while (flag);
    for (j = 0; j < K; j++)
      v[c[i].var[j]].deg++;
  }
  for (i = 0; i < N; i++) {
    v[i].cl = (int *)calloc(v[i].deg, sizeof(int));
    v[i].etaHat = (marg *)calloc(v[i].deg, sizeof(marg));
    v[i].pEta = (marg **)calloc(v[i].deg, sizeof(marg*));
    v[i].deg = 0;
  }
  for (i = 0; i < M; i++) {
    pc = c + i;
    for (j = 0; j < K; j++) {
      pv = v + pc->var[j];
      pv->cl[pv->deg] = i;
      pv->pEta[pv->deg] = pc->eta + j;
      pc->pEtaHat[j] = pv->etaHat + pv->deg;
      pv->deg++;
    }
  }
}

void updateVar(struct var * pv) {
  unsigned int conf;
  int i, j, np, nm, flag;
  double norm;
  marg new;

  // calcolo le marginali totali
  for (conf = 0; conf < (1<<Y); conf++) {
    np = numOnesIn[conf];
    nm = Y - np;
    new.prob[conf] = exp(gg / Y * (np*(np-1)/2 + nm*(nm-1)/2 - np*nm));
  }
  for (j = 0; j < pv->deg; j++)
    for (conf = 0; conf < (1<<Y); conf++)
      new.prob[conf] *= pv->etaHat[j].prob[conf];
  // controllo se sono tutte diverse da zero
  flag = 1;
  conf = 0;
  while (flag && conf < (1<<Y)) {
    if (new.prob[conf] == 0.0)
      flag = 0;
    conf++;
  }
  if (flag) {
    // se sono tutte diverse da zero caso facile
    for (i = 0; i < pv->deg; i++) {
      norm = 0.0;
      for (conf = 0; conf < (1<<Y); conf++) {
	pv->pEta[i]->prob[conf] = new.prob[conf] / pv->etaHat[i].prob[conf];
	norm += pv->pEta[i]->prob[conf];
      }
      for (conf = 0; conf < (1<<Y); conf++)
	pv->pEta[i]->prob[conf] /= norm;
    }
  } else {
    // altrimenti caso difficile
    for (i = 0; i < pv->deg; i++) {
      for (conf = 0; conf < (1<<Y); conf++) {
	np = numOnesIn[conf];
	nm = Y - np;
	pv->pEta[i]->prob[conf] = exp(gg / Y * (np*(np-1)/2 + nm*(nm-1)/2 - np*nm));
      }
      for (j = 0; j < pv->deg; j++)
	if (j != i)
	  for (conf = 0; conf < (1<<Y); conf++)
	    pv->pEta[i]->prob[conf] *= pv->etaHat[j].prob[conf];
      norm = 0.0;
      for (conf = 0; conf < (1<<Y); conf++)
	norm += pv->pEta[i]->prob[conf];
      for (conf = 0; conf < (1<<Y); conf++)
	pv->pEta[i]->prob[conf] /= norm;
    }
  }
  norm = 0.0;
  for (conf = 0; conf < (1<<Y); conf++)
    norm += new.prob[conf];
  pv->diff = 0.0;
  for (conf = 0; conf < (1<<Y); conf++) {
    new.prob[conf] /= norm;
    pv->diff += (new.prob[conf] - pv->marg.prob[conf]) * (new.prob[conf] - pv->marg.prob[conf]);
    pv->marg.prob[conf] = new.prob[conf];
  }
  pv->diff = sqrt(pv->diff);
}

/*double av_nbUnSatClause(void){
  int j;
  unsigned int conf, areAllOnes, areAllZeros;
  double prod, norm, nbSat;
  struct clause *pc;

  nbSat=0.0;
  for (pc = c; pc < c + M; pc++) {
    norm=0.0;
    for (conf = 0; conf < (1<<(K*Y)); conf++) {
      areAllOnes = ~0;
      areAllZeros = 0;
      prod = 1.0;
      for (j = 0; j < K; j++) {
        areAllOnes &= (conf >> (j*Y));
        areAllZeros |= (conf >> (j*Y));
        prod *= pc->eta[j].prob[(conf >> (j*Y)) & mask];
      }
      prod *= w[numOnesIn[areAllOnes & mask] + numOnesIn[(~areAllZeros) & mask]];
      norm += prod;
    }
    nbSat += norm;
  }
  return 1.0 - nbSat/( (double) (M));
}
*/


void updateClause(struct clause * pc) {
  int i, j;
  marg new;
  unsigned int conf, areAllOnes, areAllZeros;
  double prod, norm;
  
  for (i = 0; i < K; i++) {
    for (j = 0; j < (1<<Y); j++)
      new.prob[j] = 0.0;
    for (conf = 0; conf < (1<<(K*Y)); conf++) {
      areAllOnes = ~0;
      areAllZeros = 0;
      prod = 1.0;
      for (j = 0; j < K; j++) {
	areAllOnes &= (conf >> (j*Y));
	areAllZeros |= (conf >> (j*Y));
	if (j != i)
	  prod *= pc->eta[j].prob[(conf >> (j*Y)) & mask];
      }
      prod *= w[numOnesIn[areAllOnes & mask] + numOnesIn[(~areAllZeros) & mask]];
      new.prob[(conf >> (i*Y)) & mask] += prod;
    }
    norm = 0.0;
    for (j = 0; j < (1<<Y); j++)
      norm += new.prob[j];
    for (j = 0; j < (1<<Y); j++)
      pc->pEtaHat[i]->prob[j] = damp * pc->pEtaHat[i]->prob[j] +
	(1.-damp) * new.prob[j] / norm;
  }
}

void initMessages(void) {
  int i, j;
  struct clause *pc;
  struct var *pv;
  double norm;

  for (pc = c; pc < c + M; pc++) {
    for (i = 0; i < K; i++) {
      norm = 0.0;
      for (j = 0; j < (1<<Y); j++) {
	pc->eta[i].prob[j] = FRANDOM;
	norm += pc->eta[i].prob[j];
      }
      for (j = 0; j < (1<<Y); j++)
	pc->eta[i].prob[j] /= norm;
    }
    updateClause(pc);
  }
  for (pv = v; pv < v + N; pv++)
    updateVar(pv);
}

void oneBPstep(void) {
  struct clause *pc;
  int i;
  
  for (pc = c; pc < c + M; pc++) {
    updateClause(pc);
    for (i = 0; i < K; i++)
      updateVar(v + pc->var[i]);
  }
}

double printDiffPR(int time) {
  struct var *pv;
  int i;
  double meanDiff, meanPR, posProb, overlap;
  unsigned int localMask, conf;

  meanDiff = 0.0;
  meanPR = 0.0;
  overlap=0.0;
  for (pv = v; pv < v + N; pv++) {
    meanDiff += pv->diff;
    for (i = 0; i < Y; i++) {
      localMask = (unsigned int)1 << i;
      posProb = 0.0;
      for (conf = 0; conf < (1<<Y); conf++)
	      if (conf & localMask)
	        posProb += pv->marg.prob[conf];
      meanPR += posProb * posProb + (1.- posProb) * (1.- posProb);
      overlap += (2.0*posProb-1.0)*(2.0*posProb-1.0);
    }
  }
  printf("%i %g %g %g\n", time, meanDiff/N, meanPR/N/Y, overlap/N/Y);
  fflush(stdout);
  return meanDiff/N;
}

void printCavMarg_onfile(double alpha, int numrun, int N, double gg, double damp) {
  int i,nv;
  struct var *pv;
  char filename[1000];

  FILE * fp;
  sprintf(filename, "marg_K%d_Y%d_N%d_alpha%.3f_gamma%.3f_damp%.3f_run%d.txt", K, Y, N, alpha, gg, damp, numrun);
  fp = fopen (filename, "w+");

  fprintf(fp, "#1.v 2.superspin 3.nbones 4.marg 5.degree\n");
  nv=0;
  for (pv = v; pv < v + N; pv++) {
    nv +=1;
    for (i = 0; i < (1<<Y); i++)
      fprintf(fp, "%i %i %i %g %i\n", nv, i, numOnesIn[i], pv->marg.prob[i], pv->deg);
  }

  fclose(fp);
}

void printfMoments_onfile(int numrun, double damp, int N, double alpha, int maxIter, double temp, double meanDiff) {
  int j;
  struct var *pv;
  double energy, aveta[1<<Y], stdeta[1<<Y];
  char filename[1000];
  
  FILE * fp;
  sprintf(filename, "moments_K%d_Y%d_N%d_alpha%.3f_gamma%.3f_damp%.3f_run%d.txt", K, Y, N, alpha, gg, damp, numrun);
  fp = fopen (filename, "w+");

  fprintf(fp, "#moments 1 and 2 (crit convergence reached: meanDiff %.5f):\n", meanDiff);
  fprintf(fp, "# Y = %i   K = %i   N = %i   M = %i   alpha = %f   seed = %u\n",
	 Y, K, N, M, (float)M/N, myrand);
  fprintf(fp, "# T = %.3f   gamma = %.3f   EPS = %g   DAMP = %f\n", temp, gg, EPS, damp);

  for (j = 0; j < (1<<Y); j++) {
    aveta[j]=0.0;
    stdeta[j]=0.0;
    for (pv = v; pv < v + N; pv++) {
      aveta[j] += pv->marg.prob[j];
      stdeta[j] += pv->marg.prob[j]*pv->marg.prob[j];
    }
    aveta[j] /= N;
    stdeta[j] /= N;
    fprintf(fp, "%i %g %g\n", j, aveta[j], stdeta[j]);
  }
  /*
  energy = av_nbUnSatClause();
  fprintf(fp, "#energy:\n%.5f\n", energy);
  */

  fclose(fp);

}

int main(int argc, char *argv[]) {
  int i, maxIter, numrun;
  double alpha, meanDiff, temp;
  double restartrandom;
  if (argc != 8 && argc != 9) {
    fprintf(stderr, "usage: %s numrun N alpha T gamma damp maxIter [seed]\n", argv[0]);
    exit(EXIT_FAILURE);
  }
  numrun = atoi(argv[1]);
  N = atoi(argv[2]);
  alpha = atof(argv[3]);
  temp = atof(argv[4]);
  gg = atof(argv[5]);
  damp = atof(argv[6]);
  maxIter = atoi(argv[7]);
  if (argc == 9) {
    myrand = (unsigned)atoi(argv[8]);
    if (myrand == 2147483647)
      error("seed must be less than 2147483647");
  } else {
    FILE *devran = fopen("/dev/random","r");
    fread(&myrand, 4, 1, devran);
    fclose(devran);
  }
  M = (int)(alpha * N + 0.5);
  w[0] = 1.0;
  if (temp > 0.0)
    for (i = 1; i <= Y; i++)
      w[i] = exp(-i / temp);
  else
    for (i = 1; i <= Y; i++)
      w[i] = 0.0;
  printf("# Replicated BP for bicoloring\n");
  printf("# Y = %i   K = %i   N = %i   M = %i   alpha = %f   seed = %u\n",
	 Y, K, N, M, (float)M/N, myrand);
  printf("# T = %.3f   gamma = %.3f   EPS = %g   DAMP = %f\n", temp, gg, EPS, damp);
  initRandom();
  initNumOnes();
  initGraph();
  //restartrandom=FRANDOM;
  FILE *devran = fopen("/dev/random","r");
  fread(&myrand, 4, 1, devran);
  fclose(devran);
  initRandom();
  initMessages();
  printf("# 1:t  2:meanDiff  3:meanPR 4:overlap\n");
  for (i = 1; i <= maxIter; i++) {
    oneBPstep();
    meanDiff = printDiffPR(i);
    fflush(stdout);
    //if (meanDiff < EPS) i = maxIter;
  }
  printf("\n");
  //printfMoments_onfile(numrun, damp, N, alpha, maxIter, temp, meanDiff);
  printCavMarg_onfile(alpha, numrun, N, gg, damp); 
  return EXIT_SUCCESS;
}
