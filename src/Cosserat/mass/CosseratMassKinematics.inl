	void buildGaussPoints()
	{
		gaussPoints.clear();
		constexpr double a = 0.57735026918962576451;
		const std::array<double, 2> abscissae{-a, a};
		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			const auto [left, right] = stripPair(strip);
			const double h = stripWidth(strip);
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				const double Lk = 0.5 * (sectionLength(left, sec) + sectionLength(right, sec));
			for (unsigned int axial = 0; axial < abscissae.size(); ++axial) {
				const double sh = abscissae[axial];
				for (const double th : abscissae) {
						const double alpha = 0.5 * (1.0 + sh);
						const double s = alpha * Lk;
						const double y = 0.5 * h * (1.0 + th);
						GaussPoint gp;
					gp.strip = strip;
					gp.section = sec;
					gp.axialPoint = 2 * sec + axial;
						gp.x = (static_cast<double>(sec) + alpha) / static_cast<double>(nSections);
						gp.s = s;
						gp.alpha = alpha;
						gp.lambda = y / h;
						gp.weight = Lk * h / 4.0;
						gaussPoints.push_back(gp);
					}
				}
			}
		}
	}

	public:
	void buildReferenceWeights(const VecCoord &rest,
							   const std::vector<Transform> &referenceBases)
	{
		if (rest.size() != stateEntryCount() || referenceBases.size() != nRods)
			return;
		const SectionStrains q = toSectionStrains(rest, nRods, nSections);
		const StartPoses starts = Cosserat::shell::rodStartPoses(q, referenceBases, rodXNodes);
		for (auto &gp : gaussPoints) {
			const auto [left, right] = stripPair(gp.strip);
			const RodState stLeft = rodStateAtSectionS(
				q, starts, left, gp.section, localS(gp, left));
			const RodState stRight = rodStateAtSectionS(
				q, starts, right, gp.section, localS(gp, right));
			const Transform relative = multiply(inverseTransform(stLeft.g), stRight.g);
			const Vec6d transverseLog = se3Log(relative);
			const Mat6d relativeInverseAdjoint = adjointSE3(inverseTransform(relative));
			const Vec6d transverseLogU = rightJacobianSE3(transverseLog).inverse()
				* (rodLength(right) * stRight.xi
				   - relativeInverseAdjoint * (rodLength(left) * stLeft.xi));
			const Transform transverseStep = se3Exp(transverseLog, gp.lambda);
			const Transform shell = multiply(stLeft.g, transverseStep);
			const Vec6d xiU = adjointSE3(inverseTransform(transverseStep))
				* (rodLength(left) * stLeft.xi)
				+ rightJacobianSE3(gp.lambda * transverseLog)
					* (gp.lambda * transverseLogU);
			const auto metric = Cosserat::shell::shellReferenceMetric(
				shell, xiU, transverseLog);
			gp.weight = metric.valid
				? metric.areaJacobian / (4.0 * static_cast<double>(nSections))
				: 0.0;
		}
		invalidateCaches();
	}
	private:

	Mat6d areaInertiaMatrix() const
	{
		Mat6d M = Mat6d::Zero();
		M.diagonal() = areaInertiaDiagonal();
		return M;
	}

	Vec6d areaInertiaDiagonal() const
	{
		Vec6d diag = Vec6d::Zero();
		const double Jscale = density * thickness * thickness * thickness / 12.0;
		diag[0] = Jscale;
		diag[1] = Jscale;
		diag[2] = Jscale * drillingAlpha;
		const double m = density * thickness;
		diag[3] = m;
		diag[4] = m;
		diag[5] = m;
		return massScale * diag;
	}

	double stripWidth(const unsigned int strip) const
	{
		const auto [left, right] = stripPair(strip);
		return (rodBases[right].r - rodBases[left].r).norm();
	}

	std::pair<unsigned int, unsigned int> stripPair(const unsigned int strip) const
	{
		const unsigned int left = strip;
		const unsigned int right = closed ? ((strip + 1) % nRods) : (strip + 1);
		return {left, right};
	}

	Transform shellPose(const std::vector<std::vector<Vec6d>> &q,
						const std::vector<std::vector<Transform>> &starts,
						const GaussPoint &gp) const
	{
		const unsigned int left = stripPair(gp.strip).first;
		const RodState st0 = rodStateAtGaussCached(q, starts, left, gp);
		return multiply(st0.g, se3Exp(transverseLogAtCached(q, starts, gp), gp.lambda));
	}

	Eigen::VectorXd toVector(const VecDeriv &v, const std::size_t expectedSize) const
	{
		Eigen::VectorXd out = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(6 * expectedSize));
		for (std::size_t i = 0; i < v.size() && i < expectedSize; ++i)
			out.template segment<6>(static_cast<Eigen::Index>(6 * i)) = derivToVec6(v[i]);
		return out;
	}

	Eigen::VectorXd rodSegment(const Eigen::VectorXd &global, const unsigned int rod) const
	{
		const Eigen::Index r = rodDofCount();
		const Eigen::Index base = static_cast<Eigen::Index>(rod) * r;
		Eigen::VectorXd out = Eigen::VectorXd::Zero(r);
		if (base >= 0 && base + r <= global.size())
			out = global.segment(base, r);
		return out;
	}

	std::pair<Mat6d, Mat6d> exactSectionOperators(const Vec6d &xi, const double span) const
	{
		const Vec6d Omega = span * xi;
		const Transform inverseStep = inverseTransform(se3Exp(xi, span));
		return {adjointSE3(inverseStep), span * rightJacobianSE3(Omega)};
	}

	template<typename SectionStrains>
	RodFirstTraceCache buildRodFirstTraceCache(const SectionStrains &q) const
	{
		RodFirstTraceCache cache(nRods);
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			const Eigen::Index r = rodDofCount();
			MatX6d zetaStart = MatX6d::Zero(r, 6);
			cache[rod].starts.resize(nSections);
			cache[rod].sectionSteps.resize(nSections);
			cache[rod].gaussZeta.resize(2 * nSections);
			cache[rod].gaussSteps.resize(2 * nSections);
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				cache[rod].starts[sec] = zetaStart;
				for (unsigned int axial = 0; axial < 2; ++axial) {
					const double alpha = 0.5 * (1.0 + (axial == 0 ? -0.57735026918962576451 : 0.57735026918962576451));
					const auto [A, B] = exactSectionOperators(q[rod][sec], alpha * sectionLength(rod, sec));
					MatX6d zeta = cache[rod].starts[sec] * A.transpose();
					addSectionDxiNT(zeta, sec, B, rodDofCount());
					cache[rod].gaussZeta[2 * sec + axial] = std::move(zeta);
					cache[rod].gaussSteps[2 * sec + axial] = ExactGaussStep{A, B};
				}
				const auto [A, B] = exactSectionOperators(q[rod][sec], sectionLength(rod, sec));
				cache[rod].sectionSteps[sec] = ExactGaussStep{A, B};
				zetaStart = zetaStart * A.transpose();
				addSectionDxiNT(zetaStart, sec, B, r);
			}
		}
		return cache;
	}

	RodMotionTrace buildRodMotionTrace(
			const std::vector<std::vector<Vec6d>> &q,
			const Eigen::VectorXd &qdotRod,
			const unsigned int rod,
			const RodFirstTrace &firstTrace) const
	{
		RodMotionTrace trace;
		trace.gaussVelocity.assign(2 * nSections, Vec6d::Zero());
		trace.gaussZetaAcceleration.assign(2 * nSections, Vec6d::Zero());
		if (qdotRod.size() != rodDofCount()
			|| firstTrace.gaussSteps.size() != 2 * nSections
			|| firstTrace.sectionSteps.size() != nSections)
			return trace;

		Vec6d etaStart = Vec6d::Zero();
		Vec6d accelerationStart = Vec6d::Zero();
		for (unsigned int sec = 0; sec < nSections; ++sec) {
			const Vec6d rate = qdotRod.template segment<6>(static_cast<Eigen::Index>(6 * sec));
			for (unsigned int axial = 0; axial < 2; ++axial) {
				const std::size_t index = 2 * sec + axial;
				const double span = (axial == 0
					? 0.21132486540518711775 : 0.78867513459481288225)
					* sectionLength(rod, sec);
				const Mat6d &A = firstTrace.gaussSteps[index].A;
				const Mat6d &B = firstTrace.gaussSteps[index].B;
				const Vec6d relativeVelocity = B * rate;
				const Mat6d ADot = -adSE3(relativeVelocity) * A;
				const Vec6d bDotRate = span * rightJacobianDirectionalActionSE3(
					span * q[rod][sec], span * rate, rate);
				trace.gaussVelocity[index] = A * etaStart + relativeVelocity;
				trace.gaussZetaAcceleration[index] =
					ADot * etaStart + A * accelerationStart + bDotRate;
			}

			const double span = sectionLength(rod, sec);
			const Mat6d &A = firstTrace.sectionSteps[sec].A;
			const Mat6d &B = firstTrace.sectionSteps[sec].B;
			const Vec6d relativeVelocity = B * rate;
			const Mat6d ADot = -adSE3(relativeVelocity) * A;
			const Vec6d bDotRate = span * rightJacobianDirectionalActionSE3(
				span * q[rod][sec], span * rate, rate);
			accelerationStart = ADot * etaStart + A * accelerationStart + bDotRate;
			etaStart = A * etaStart + relativeVelocity;
		}
		return trace;
	}

	const MatX6d &zetaRodAtGauss(const std::vector<std::vector<Vec6d>> &q,
									 const unsigned int rod,
									 const GaussPoint &gp,
									 const RodFirstTrace &trace) const
	{
		SOFA_UNUSED(q);
		SOFA_UNUSED(rod);
		return trace.gaussZeta[gp.axialPoint];
	}
