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
				for (const double sh : abscissae) {
					for (const double th : abscissae) {
						const double alpha = 0.5 * (1.0 + sh);
						const double s = alpha * Lk;
						const double y = 0.5 * h * (1.0 + th);
						GaussPoint gp;
						gp.strip = strip;
						gp.section = sec;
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

	Eigen::VectorXd gather(const Eigen::VectorXd &global, const std::vector<int> &active) const
	{
		Eigen::VectorXd out = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(active.size()));
		for (std::size_t i = 0; i < active.size(); ++i)
			if (active[i] >= 0 && active[i] < global.size())
				out[static_cast<Eigen::Index>(i)] = global[active[i]];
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

		const std::array<Mat6d, 6> &adBasis() const
		{
			static const std::array<Mat6d, 6> basis = [] {
				std::array<Mat6d, 6> out{};
				for (int c = 0; c < 6; ++c) {
					Vec6d e = Vec6d::Zero();
					e[c] = 1.0;
					out[static_cast<std::size_t>(c)] = adSE3(e);
				}
				return out;
			}();
			return basis;
		}

	std::pair<std::vector<MatX6d>, std::vector<MatX6d>>
	zetaTraceTaylor1Local(const std::vector<std::vector<Vec6d>> &q,
						  const unsigned int rod,
						  const std::vector<int> &activePos,
						  const Eigen::Index m,
						  const AdCache &adCache) const
	{
		return Cosserat::shell::buildTaylor1LocalTrace(
				q, rod, m, adCache,
				[this](const unsigned int r, const unsigned int s) { return sectionLength(r, s); },
				[this, &activePos, rod](const unsigned int s) { return sectionLocalIndices(nSections, rod, s, activePos); });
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
		const AdCache adCache = buildAdCache(q);
		RodFirstTraceCache cache(nRods);
		for (unsigned int rod = 0; rod < nRods; ++rod)
			cache[rod].starts = exactRecursiveKinematics
				? zetaTraceExactRod(q, rod)
				: zetaTraceTaylor1Rod(q, rod, adCache);
		return cache;
	}

		RodSecondTrace zetaTraceTaylor1SecondRod(const std::vector<std::vector<Vec6d>> &q,
													const unsigned int rod,
													const AdCache &adCache) const
		{
			SOFA_UNUSED(q);
			return Cosserat::shell::buildTaylor1SecondRodTrace(
					rod, rodDofCount(), adCache,
					[this](const unsigned int r, const unsigned int s) { return sectionLength(r, s); },
					[this](const int c) { return adBasis()[static_cast<std::size_t>(c)]; }, false);
		}

		template<typename SectionStrains>
		RodSecondTraceCache buildRodSecondTraceCache(const SectionStrains &q) const
		{
			const AdCache adCache = buildAdCache(q);
			RodSecondTraceCache cache(nRods);
			for (unsigned int rod = 0; rod < nRods; ++rod)
				cache[rod] = zetaTraceTaylor1SecondRod(q, rod, adCache);
			return cache;
		}

	std::vector<MatX6d>
	zetaTraceTaylor1DirectionalLocal(const std::vector<std::vector<Vec6d>> &q,
									 const Eigen::VectorXd &qdotActive,
									 const unsigned int rod,
									 const std::vector<int> &activePos,
									 const Eigen::Index m,
									 const std::vector<MatX6d> &traceStarts) const
	{
		MatX6d zetaDotStart = MatX6d::Zero(m, 6);
		std::vector<MatX6d> starts;
		starts.reserve(nSections);
		if (traceStarts.size() < nSections) {
			for (unsigned int sec = 0; sec < nSections; ++sec)
				starts.push_back(zetaDotStart);
			return starts;
		}
		for (unsigned int sec = 0; sec < nSections; ++sec) {
			starts.push_back(zetaDotStart);
			const double Lk = sectionLength(rod, sec);
			const Mat6d A = adSE3(q[rod][sec]);
			const auto secLocal = sectionLocalIndices(nSections, rod, sec, activePos);
			const Vec6d dq = localDirection(secLocal, qdotActive);
			const Mat6d dA = adSE3(dq);
			const Mat6d M = Mat6d::Identity() - Lk * A;
			const Mat6d dM = -Lk * dA;
			const Mat6d dN = -0.5 * Lk * Lk * dA;
			MatX6d zetaDotEnd = zetaDotStart * M.transpose() + traceStarts[sec] * dM.transpose();
			addLocalDxiNT(zetaDotEnd, secLocal, dN);
			zetaDotStart = zetaDotEnd;
			}
			return starts;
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
			const Vec6d relativeVelocity = rightJacobianSE3(Omega) * OmegaDot;
			const Mat6d ADot = -adSE3(relativeVelocity) * A;
			const Mat6d BDot = span * rightJacobianDirectionalSE3(Omega, OmegaDot);
			zetaDotStart = zetaDotStart * A.transpose() + traceStarts[sec] * ADot.transpose();
			addSectionDxiNT(zetaDotStart, sec, BDot, r);
		}
		return starts;
	}

			ZetaFirst zetaTaylor1LocalAtX(const std::vector<std::vector<Vec6d>> &q,
										  const unsigned int rod,
										  const double x,
								  const std::vector<int> &activePos,
								  const Eigen::Index,
								  const std::vector<MatX6d> &traceStarts) const
	{
		const auto [sec, s] = sectionAndSFromUnitX(rod, x);
		const Mat6d A = adSE3(q[rod][sec]);
		const auto secLocal = sectionLocalIndices(nSections, rod, sec, activePos);
		ZetaFirst out;
		out.zetaStart = traceStarts[sec];
		out.zeta = Cosserat::shell::evaluateTaylor1Local(out.zetaStart, A, s, secLocal);
		return out;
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
			const std::vector<MatX6d> &zetaDotTraceStarts) const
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
		const auto [A, B] = exactSectionOperators(q[rod][sec], span);
		const Vec6d relativeVelocity = rightJacobianSE3(Omega) * OmegaDot;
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

		ZetaDirectional zetaTaylor1DirectionalLocalAtGauss(const std::vector<std::vector<Vec6d>> &q,
														   const Eigen::VectorXd &qdotActive,
														   const unsigned int rod,
													   const GaussPoint &gp,
													   const std::vector<int> &activePos,
													   const std::vector<MatX6d> &traceStarts,
													   const std::vector<MatX6d> &zetaDotTraceStarts) const
	{
		const unsigned int sec = gp.section;
		const double s = localS(gp, rod);
		const Mat6d A = adSE3(q[rod][sec]);
		const auto secLocal = sectionLocalIndices(nSections, rod, sec, activePos);
		const Vec6d dq = localDirection(secLocal, qdotActive);
		const Mat6d dA = adSE3(dq);
		const Mat6d M = Mat6d::Identity() - s * A;
		const Mat6d N = s * Mat6d::Identity() - 0.5 * s * s * A;
		const Mat6d dM = -s * dA;
		const Mat6d dN = -0.5 * s * s * dA;

		ZetaDirectional out;
		if (traceStarts.size() <= sec || zetaDotTraceStarts.size() <= sec) {
			out.zeta = MatX6d::Zero(qdotActive.size(), 6);
			out.zetaDot = MatX6d::Zero(qdotActive.size(), 6);
			return out;
		}
		out.zeta = traceStarts[sec] * M.transpose();
		addLocalDxiNT(out.zeta, secLocal, N);
		out.zetaDot = zetaDotTraceStarts[sec] * M.transpose() + traceStarts[sec] * dM.transpose();
		addLocalDxiNT(out.zetaDot, secLocal, dN);
		return out;
	}

	SecondTrace zetaTraceTaylor1SecondLocal(const std::vector<std::vector<Vec6d>> &q,
											const unsigned int rod,
											const std::vector<int> &activePos,
											const Eigen::Index m,
											const AdCache &adCache) const
	{
		SOFA_UNUSED(q);
		return Cosserat::shell::buildTaylor1SecondLocalTrace(
				rod, m, adCache,
				[this](const unsigned int r, const unsigned int s) { return sectionLength(r, s); },
				[this, &activePos, rod](const unsigned int s) { return sectionLocalIndices(nSections, rod, s, activePos); },
				[this](const int c) { return adBasis()[static_cast<std::size_t>(c)]; });
	}

	Tensor6 tensorAffine(const Tensor6 &a, const Tensor6 &b, const double lambda) const
	{
		const Eigen::Index n = a.a[0].rows();
		Tensor6 out(n);
		for (int i = 0; i < 6; ++i)
			out.a[i] = (1.0 - lambda) * a.a[i] + lambda * b.a[i];
		return out;
	}
