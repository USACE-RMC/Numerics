namespace Numerics.Mathematics.SpecialFunctions
{
    /// <summary>
    /// The factors of the incomplete beta function that depend only on its two shapes, computed once for a caller that
    /// evaluates many probabilities at the same shapes.
    /// </summary>
    /// <remarks>
    /// <para>
    ///     <b> Authors: </b>
    ///     Haden Smith, USACE Risk Management Center, cole.h.smith@usace.army.mil
    /// </para>
    /// <para>
    /// The incomplete beta function exchanges its shapes where x is large, so each factor is kept for both orders. Every
    /// factor is made with the expression <see cref="Beta"/> uses without it, so the results are bit for bit the same. An
    /// instance does not change and can be read by several threads.
    /// </para>
    /// </remarks>
    internal sealed class BetaShapeFactors
    {
        /// <summary>
        /// Computes the factors of two shapes.
        /// </summary>
        /// <param name="a">The first shape, positive.</param>
        /// <param name="b">The second shape, positive.</param>
        internal BetaShapeFactors(double a, double b)
        {
            A = a;
            B = b;
            _ratioAB = ComputeGammaRatio(a, b);
            _ratioBA = ComputeGammaRatio(b, a);
            _logAB = Beta.LogFunction(a, b);
            _logBA = Beta.LogFunction(b, a);
        }

        private readonly double _ratioAB;
        private readonly double _ratioBA;
        private readonly double _logAB;
        private readonly double _logBA;

        /// <summary>
        /// The first shape.
        /// </summary>
        internal double A { get; }

        /// <summary>
        /// The second shape.
        /// </summary>
        internal double B { get; }

        /// <summary>
        /// Returns Γ(a + b) / (Γ(a) Γ(b)) for the two shapes in either order, or computes it for other shapes.
        /// </summary>
        /// <param name="a">The first shape.</param>
        /// <param name="b">The second shape.</param>
        /// <returns>The ratio.</returns>
        internal double GammaRatio(double a, double b)
        {
            if (a == A && b == B) return _ratioAB;
            if (a == B && b == A) return _ratioBA;
            return ComputeGammaRatio(a, b);
        }

        /// <summary>
        /// Returns ln B(a, b) for the two shapes in either order, or computes it for other shapes.
        /// </summary>
        /// <param name="a">The first shape.</param>
        /// <param name="b">The second shape.</param>
        /// <returns>The logarithm of the beta function.</returns>
        internal double LogBeta(double a, double b)
        {
            if (a == A && b == B) return _logAB;
            if (a == B && b == A) return _logBA;
            return Beta.LogFunction(a, b);
        }

        /// <summary>
        /// Computes Γ(a + b) / (Γ(a) Γ(b)).
        /// </summary>
        /// <param name="a">The first shape.</param>
        /// <param name="b">The second shape.</param>
        /// <returns>The ratio.</returns>
        internal static double ComputeGammaRatio(double a, double b)
        {
            return Gamma.Function(a + b) / (Gamma.Function(a) * Gamma.Function(b));
        }
    }
}
