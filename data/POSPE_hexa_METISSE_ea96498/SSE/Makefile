CMPLR ?= gfortran
FFLAGS ?= -O2 -ffixed-line-length-132

SRCS = \
	sse_cl.f \
	deltat.f \
	evolv1.f \
	hrdiag.f \
	kick.f \
	mlwind.f \
	mrenv.f \
	ran3.f \
	star.f \
	zcnsts.f \
	zfuncs.f

OBJS = $(SRCS:.f=.o)

.PHONY: all clean

all: sse_cl

sse_cl: $(OBJS) const_bse.h zdata.h
	$(CMPLR) $(FFLAGS) $(OBJS) -o $@

%.o: %.f
	$(CMPLR) $(FFLAGS) -c $<

clean:
	rm -f $(OBJS) sse_cl
