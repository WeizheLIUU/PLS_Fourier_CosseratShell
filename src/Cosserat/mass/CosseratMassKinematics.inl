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
		const auto [left, right] = stripPair(gp.strip);
		const RodState st0 = rodStateAtSectionS(q, starts, left, gp.section, localS(gp, left));
		const RodState st1 = rodStateAtSectionS(q, starts, right, gp.section, localS(gp, right));
		const Mat3d A = st0.g.R.transpose() * st1.g.R;
		const Vec3d theta = so3Log(A);
		Transform out;
		out.R = st0.g.R * so3Exp(gp.lambda * theta);
		out.r = (1.0 - gp.lambda) * st0.g.r + gp.lambda * st1.g.r;
		return out;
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

	std::vector<MatX6d> zetaTraceTaylor1Rod(const std::vector<std::vector<Vec6d>> &q,
											const unsigned int rod,
											const AdCache &adCache) const
	{
		return Cosserat::shell::buildTaylor1RodTrace(
				q, rod, rodDofCount(), adCache,
				[this](const unsigned int r, const unsigned int s) { return sectionLength(r, s); });
	}

	std::pair<Mat6d, Mat6d> exactSectionOperators(const Vec6d &xi, const double span) const
	{
		const Vec6d Omega = span * xi;
		const Transform inverseStep = inverseTransform(se3Exp(xi, span));
		return {adjointSE3(inverseStep), span * rightJacobianSE3(Omega)};
	}

	std::vector<MatX6d> zetaTraceExactRod(const std::vector<std::vector<Vec6d>> &q,
										 const unsigned int rod) const
	{
		const Eigen::Index r = rodDofCount();
		MatX6d zetaStart = MatX6d::Zero(r, 6);
		std::vector<MatX6d> starts;
		starts.reserve(nSections);
		for (unsigned int sec = 0; sec < nSections; ++sec) {
			starts.push_back(zetaStart);
			const auto [A, B] = exactSectionOperators(q[rod][sec], sectionLength(rod, sec));
			zetaStart = zetaStart * A.transpose();
			addSectionDxiNT(zetaStart, sec, B, r);
		}
		return starts;
	}

		template<typename SectionStrains>
	RodFirstTraceCache buildRodFirstTraceCache(const SectionStrains &q) const
	{
		const AdCache adCache = Cosserat::shell::buildAdCache(q);
		RodFirstTraceCache cache(nRods);
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			cache[rod].starts = exactRecursiveKinematics
				? zetaTraceExactRod(q, rod)
				: zetaTraceTaylor1Rod(q, rod, adCache);
			if (exactRecursiveKinematics) {
				cache[rod].gaussZeta.resize(2 * nSections);
				cache[rod].gaussSteps.resize(2 * nSections);
				for (unsigned int sec = 0; sec < nSections; ++sec) {
					for (unsigned int axial = 0; axial < 2; ++axial) {
						const double alpha = 0.5 * (1.0 + (axial == 0 ? -0.57735026918962576451 : 0.57735026918962576451));
						const auto [A, B] = exactSectionOperators(q[rod][sec], alpha * sectionLength(rod, sec));
						MatX6d zeta = cache[rod].starts[sec] * A.transpose();
						addSectionDxiNT(zeta, sec, B, rodDofCount());
						cache[rod].gaussZeta[2 * sec + axial] = std::move(zeta);
						cache[rod].gaussSteps[2 * sec + axial] = ExactGaussStep{A, B};
					}
				}
			}
		}
		return cache;
	}

		std::vector<MatX6d>
		zetaTraceTaylor1DirectionalRod(const std::vector<std::vector<Vec6d>> &q,
									   const Eigen::VectorXd &qdotRod,
									   const unsigned int rod,
									   const std::vector<MatX6d> &traceStarts) const
		{
			const Eigen::Index r = rodDofCount();
			MatX6d zetaDotStart = MatX6d::Zero(r, 6);
			std::vector<MatX6d> starts;
			starts.reserve(nSections);
			if (traceStarts.size() < nSections || qdotRod.size() != r) {
				for (unsigned int sec = 0; sec < nSections; ++sec)
					starts.push_back(zetaDotStart);
				return starts;
			}
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				starts.push_back(zetaDotStart);
				const double Lk = sectionLength(rod, sec);
				const Mat6d A = adSE3(q[rod][sec]);
				const Vec6d dq = qdotRod.template segment<6>(static_cast<Eigen::Index>(6 * sec));
				const Mat6d dA = adSE3(dq);
				const Mat6d M = Mat6d::Identity() - Lk * A;
				const Mat6d dM = -Lk * dA;
				const Mat6d dN = -0.5 * Lk * Lk * dA;
				MatX6d zetaDotEnd = zetaDotStart * M.transpose() + traceStarts[sec] * dM.transpose();
				addSectionDxiNT(zetaDotEnd, sec, dN, r);
				zetaDotStart = zetaDotEnd;
			}
			return starts;
		}

	std::vector<MatX6d> zetaTraceExactDirectionalRod(
			const std::vector<std::vector<Vec6d>> &q,
			const Eigen::VectorXd &qdotRod,
			const unsigned int rod,
			const std::vector<MatX6d> &traceStarts) const
	{
		const Eigen::Index r = rodDofCount();
		MatX6d zetaDotStart = MatX6d::Zero(r, 6);
		std::vector<MatX6d> starts;
		starts.reserve(nSections);
		if (traceStarts.size() < nSections || qdotRod.size() != r) {
			starts.assign(nSections, zetaDotStart);
			return starts;
		}
		for (unsigned int sec = 0; sec < nSections; ++sec) {
			starts.push_back(zetaDotStart);
			const double span = sectionLength(rod, sec);
			const Vec6d Omega = span * q[rod][sec];
			const Vec6d OmegaDot = span * qdotRod.template segment<6>(static_cast<Eigen::Index>(6 * sec));
			const auto [A, B] = exactSectionOperators(q[rod][sec], span);
			const Vec6d relativeVelocity = B * qdotRod.template segment<6>(static_cast<Eigen::Index>(6 * sec));
			const Mat6d ADot = -adSE3(relativeVelocity) * A;
			const Mat6d BDot = span * rightJacobianDirectionalSE3(Omega, OmegaDot);
			zetaDotStart = zetaDotStart * A.transpose() + traceStarts[sec] * ADot.transpose();
			addSectionDxiNT(zetaDotStart, sec, BDot, r);
		}
		return starts;
	}

	ZetaFirst zetaTaylor1RodAtGauss(const std::vector<std::vector<Vec6d>> &q,
									const unsigned int rod,
									const GaussPoint &gp,
									const std::vector<MatX6d> &traceStarts) const
	{
		const unsigned int sec = gp.section;
		const double s = localS(gp, rod);
		const Eigen::Index r = rodDofCount();
		const Mat6d A = adSE3(q[rod][sec]);
		ZetaFirst out;
		out.zetaStart = traceStarts[sec];
		out.zeta = Cosserat::shell::evaluateTaylor1Rod(out.zetaStart, A, s, sec, r);
		return out;
	}

	ZetaFirst zetaExactRodAtGauss(const std::vector<std::vector<Vec6d>> &q,
								 const unsigned int rod,
								 const GaussPoint &gp,
								 const std::vector<MatX6d> &traceStarts) const
	{
		const unsigned int sec = gp.section;
		const Eigen::Index r = rodDofCount();
		ZetaFirst out;
		if (traceStarts.size() <= sec) {
			out.zetaStart = MatX6d::Zero(r, 6);
			out.zeta = out.zetaStart;
			return out;
		}
		out.zetaStart = traceStarts[sec];
		const auto [A, B] = exactSectionOperators(q[rod][sec], localS(gp, rod));
		out.zeta = out.zetaStart * A.transpose();
		addSectionDxiNT(out.zeta, sec, B, r);
		return out;
	}

	ZetaFirst zetaRodAtGauss(const std::vector<std::vector<Vec6d>> &q,
							const unsigned int rod,
							const GaussPoint &gp,
							const std::vector<MatX6d> &traceStarts) const
	{
		return exactRecursiveKinematics
			? zetaExactRodAtGauss(q, rod, gp, traceStarts)
			: zetaTaylor1RodAtGauss(q, rod, gp, traceStarts);
	}

	MatX6d zetaRodAtGauss(const std::vector<std::vector<Vec6d>> &q,
							const unsigned int rod,
							const GaussPoint &gp,
							const RodFirstTrace &trace) const
	{
		if (exactRecursiveKinematics && gp.axialPoint < trace.gaussZeta.size())
			return trace.gaussZeta[gp.axialPoint];
		return zetaRodAtGauss(q, rod, gp, trace.starts).zeta;
	}

		ZetaDirectional zetaTaylor1DirectionalRodAtGauss(const std::vector<std::vector<Vec6d>> &q,
														 const Eigen::VectorXd &qdotRod,
														 const unsigned int rod,
														 const GaussPoint &gp,
														 const std::vector<MatX6d> &traceStarts,
														 const std::vector<MatX6d> &zetaDotTraceStarts) const
		{
			const unsigned int sec = gp.section;
			const double s = localS(gp, rod);
			const Eigen::Index r = rodDofCount();
			ZetaDirectional out;
			if (traceStarts.size() <= sec || zetaDotTraceStarts.size() <= sec || qdotRod.size() != r) {
				out.zeta = MatX6d::Zero(r, 6);
				out.zetaDot = MatX6d::Zero(r, 6);
				return out;
			}

			const Mat6d A = adSE3(q[rod][sec]);
			const Vec6d dq = qdotRod.template segment<6>(static_cast<Eigen::Index>(6 * sec));
			const Mat6d dA = adSE3(dq);
			const Mat6d M = Mat6d::Identity() - s * A;
			const Mat6d N = s * Mat6d::Identity() - 0.5 * s * s * A;
			const Mat6d dM = -s * dA;
			const Mat6d dN = -0.5 * s * s * dA;

			out.zeta = traceStarts[sec] * M.transpose();
			addSectionDxiNT(out.zeta, sec, N, r);
			out.zetaDot = zetaDotTraceStarts[sec] * M.transpose() + traceStarts[sec] * dM.transpose();
			addSectionDxiNT(out.zetaDot, sec, dN, r);
			return out;
		}

	ZetaDirectional zetaExactDirectionalRodAtGauss(
			const std::vector<std::vector<Vec6d>> &q,
			const Eigen::VectorXd &qdotRod,
			const unsigned int rod,
			const GaussPoint &gp,
			const std::vector<MatX6d> &traceStarts,
			const std::vector<MatX6d> &zetaDotTraceStarts,
			const ExactGaussStep *cachedStep = nullptr) const
	{
		const unsigned int sec = gp.section;
		const Eigen::Index r = rodDofCount();
		ZetaDirectional out;
		if (traceStarts.size() <= sec || zetaDotTraceStarts.size() <= sec || qdotRod.size() != r) {
			out.zeta = MatX6d::Zero(r, 6);
			out.zetaDot = MatX6d::Zero(r, 6);
			return out;
		}
		const double span = localS(gp, rod);
		const Vec6d Omega = span * q[rod][sec];
		const Vec6d OmegaDot = span * qdotRod.template segment<6>(static_cast<Eigen::Index>(6 * sec));
			const Mat6d A = cachedStep ? cachedStep->A : exactSectionOperators(q[rod][sec], span).first;
			const Mat6d B = cachedStep ? cachedStep->B : exactSectionOperators(q[rod][sec], span).second;
			const Vec6d relativeVelocity = B * qdotRod.template segment<6>(static_cast<Eigen::Index>(6 * sec));
		const Mat6d ADot = -adSE3(relativeVelocity) * A;
		const Mat6d BDot = span * rightJacobianDirectionalSE3(Omega, OmegaDot);
		out.zeta = traceStarts[sec] * A.transpose();
		addSectionDxiNT(out.zeta, sec, B, r);
		out.zetaDot = zetaDotTraceStarts[sec] * A.transpose() + traceStarts[sec] * ADot.transpose();
		addSectionDxiNT(out.zetaDot, sec, BDot, r);
		return out;
	}

	ZetaDirectional zetaDirectionalRodAtGauss(
			const std::vector<std::vector<Vec6d>> &q,
			const Eigen::VectorXd &qdotRod,
			const unsigned int rod,
			const GaussPoint &gp,
			const std::vector<MatX6d> &traceStarts,
			const std::vector<MatX6d> &zetaDotTraceStarts) const
	{
		return exactRecursiveKinematics
			? zetaExactDirectionalRodAtGauss(q, qdotRod, rod, gp, traceStarts, zetaDotTraceStarts)
			: zetaTaylor1DirectionalRodAtGauss(q, qdotRod, rod, gp, traceStarts, zetaDotTraceStarts);
	}

	ZetaDirectional zetaDirectionalRodAtGauss(
			const std::vector<std::vector<Vec6d>> &q,
			const Eigen::VectorXd &qdotRod,
			const unsigned int rod,
			const GaussPoint &gp,
			const RodFirstTrace &trace,
			const std::vector<MatX6d> &zetaDotTraceStarts) const
	{
		if (!exactRecursiveKinematics)
			return zetaTaylor1DirectionalRodAtGauss(q, qdotRod, rod, gp, trace.starts, zetaDotTraceStarts);
		const ExactGaussStep *step = gp.axialPoint < trace.gaussSteps.size()
			? &trace.gaussSteps[gp.axialPoint] : nullptr;
		ZetaDirectional out = zetaExactDirectionalRodAtGauss(q, qdotRod, rod, gp, trace.starts, zetaDotTraceStarts, step);
		if (gp.axialPoint < trace.gaussZeta.size())
			out.zeta = trace.gaussZeta[gp.axialPoint];
		return out;
	}
