"""Smooth cap on the second scalar gate. No alteration of orbitals or backflow."""


def patch(s):
    i = s.index("double extra_block(")
    m = s.index(" double norm=0;", i)
    # z, first and second are the unscaled value and the scaled derivatives.
    return s[:m] + """
 const double arg=2*(scale*z+7.5);
 const double slope=1/(1+exp(arg));
 z-=(fmax(0.,arg)+log1p(exp(-fabs(arg))))/(2*scale);
 second=slope*second-2*slope*(1-slope)*first*first;
 first*=slope;
""" + s[m:]


if __name__ == "__main__":
    import gasbuild
    import scalar
    from plane import data, out

    gasbuild.build(128, capped=True)
    scalar.make(128, capped=True)
    d = data("last128")
    out("cap128", dict(d, parent="last128", ceiling=-7.5, inverseWidth=2.0))
