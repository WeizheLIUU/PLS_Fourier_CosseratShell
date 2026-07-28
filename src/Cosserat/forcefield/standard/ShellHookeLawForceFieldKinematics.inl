	double strainEnergyDensityAt(const SectionStrains &q,
								 const StartPoses &starts,
								 const SectionStrains &qRef,
								 const StartPoses &startsRef,
								 const unsigned int strip,
								 const double x,
								 const double lambda) const
	{
		const ShellState state = shellStrainAt(q, starts, strip, x, lambda);
		const ShellState ref = shellStrainAt(qRef, startsRef, strip, x, lambda);
		const Vec12d delta = state.Xi - ref.Xi;
		return 0.5 * delta.dot(materialMatrixForStrip(strip) * delta);
	}

	double drawScalarAt(const SectionStrains &q,
						const StartPoses &starts,
						const SectionStrains &qRef,
						const StartPoses &startsRef,
						const unsigned int strip,
						const double x,
						const double lambda) const
	{
		const ShellState state = shellStrainAt(q, starts, strip, x, lambda);
		const ShellState ref = shellStrainAt(qRef, startsRef, strip, x, lambda);
		const Vec12d delta = state.Xi - ref.Xi;
		if (drawColorQuantity == "strainNorm")
			return delta.norm();
		return 0.5 * delta.dot(materialMatrixForStrip(strip) * delta);
	}

	// PCS strain is discontinuous at an axial section boundary.  The mechanics
	// retains that discontinuity.  For visualization only, project its scalar to
	// shared axial nodes by averaging the two one-sided limits, then linearly
	// interpolate the nodal values inside each section.  This is the usual
	// discontinuous-cell to continuous-vertex post-processing operation.
	double drawOverlayScalarAt(const SectionStrains &q,
							   const StartPoses &starts,
							   const SectionStrains &qRef,
							   const StartPoses &startsRef,
							   const unsigned int strip,
							   const double x,
							   const double lambda) const
	{
		const double u = std::clamp(x, 0.0, 1.0);
		const double epsilon = std::min(1.0e-14, 0.25 / static_cast<double>(nSections));
		const auto nodeScalar = [&](const unsigned int node) {
			const double nodeU = static_cast<double>(node) / static_cast<double>(nSections);
			if (node == 0 || node == nSections)
				return drawScalarAt(q, starts, qRef, startsRef, strip, nodeU, lambda);
			const double left = drawScalarAt(q, starts, qRef, startsRef, strip, nodeU - epsilon, lambda);
			const double right = drawScalarAt(q, starts, qRef, startsRef, strip, nodeU + epsilon, lambda);
			return 0.5 * (left + right);
		};

		const double scaled = u * static_cast<double>(nSections);
		const unsigned int section = std::min<unsigned int>(nSections - 1, static_cast<unsigned int>(scaled));
		const double alpha = std::clamp(scaled - static_cast<double>(section), 0.0, 1.0);
		return (1.0 - alpha) * nodeScalar(section) + alpha * nodeScalar(section + 1);
	}

		void drawStrainEnergyOverlay(
				const sofa::core::visual::VisualParams *vparams,
				const VecCoord &x,
				const ShellHookeLawForceField<DataTypes> &owner) const
		{
			if (!drawStrainEnergy || !vparams || !vparams->drawTool())
				return;
			if (!vparams->displayFlags().getShowForceFields())
				return;
			if (x.size() != stateEntryCount() || referenceRest.size() != stateEntryCount())
				return;

			const SectionStrains q = toSectionStrains(x, nRods, nSections);
			const std::vector<Transform> bases = currentRodBases(owner, true);
			const StartPoses starts = Cosserat::shell::rodStartPoses(q, bases, rodXNodes);
			const SectionStrains qRef = toSectionStrains(referenceRest, nRods, nSections);
			const StartPoses startsRef = Cosserat::shell::rodStartPoses(qRef, rodBases, rodXNodes);

		std::vector<sofa::type::Vec3> points;
		std::vector<double> scalars;
		// Preserve the user-selected local minimum while keeping sparse shells
		// visually smooth in both material directions.
		const auto adaptiveSamples = [](const unsigned int configured, const unsigned int patchCount) {
			constexpr unsigned int targetSamples = 48;
			constexpr unsigned int maxSamplesPerPatch = 24;
			const unsigned int required = std::max(
					1u, (targetSamples + std::max(1u, patchCount) - 1) / std::max(1u, patchCount));
			return std::min(maxSamplesPerPatch, std::max(configured, required));
		};
		const unsigned int axialSamples = adaptiveSamples(drawSamplesPerSection, nSections);
		const unsigned int transverseSamples = adaptiveSamples(drawSamplesPerStrip, stripCount());
		const std::size_t quadCount = static_cast<std::size_t>(stripCount())
									* nSections
									* axialSamples
									* transverseSamples;
		points.reserve(4 * quadCount);
		scalars.reserve(4 * quadCount);

		const auto addVertex = [&](const SectionStrains &qNow,
								   const StartPoses &startsNow,
								   const unsigned int strip,
								   const double xSample,
								   const double lambda) {
			const ShellState state = shellStrainAt(qNow, startsNow, strip, xSample, lambda);
			const double e = drawOverlayScalarAt(qNow, startsNow, qRef, startsRef, strip, xSample, lambda);
			points.push_back(toSofaVec3(state.g.r));
			scalars.push_back(e);
		};

		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				const double x0 = static_cast<double>(sec) / static_cast<double>(nSections);
				const double x1 = static_cast<double>(sec + 1) / static_cast<double>(nSections);
				for (unsigned int ia = 0; ia < axialSamples; ++ia) {
					const double a0 = static_cast<double>(ia) / axialSamples;
					const double a1 = static_cast<double>(ia + 1) / axialSamples;
					const double xa = (1.0 - a0) * x0 + a0 * x1;
					const double xb = (1.0 - a1) * x0 + a1 * x1;
					for (unsigned int il = 0; il < transverseSamples; ++il) {
						const double l0 = static_cast<double>(il) / transverseSamples;
						const double l1 = static_cast<double>(il + 1) / transverseSamples;
						addVertex(q, starts, strip, xa, l0);
						addVertex(q, starts, strip, xa, l1);
						addVertex(q, starts, strip, xb, l1);
						addVertex(q, starts, strip, xb, l0);
					}
				}
			}
			}

			if (!points.empty()) {
				double minValue = drawEnergyMin;
			double maxValue = drawEnergyMax;
			if (drawAutoRange) {
				minValue = 0.0;
				maxValue = 0.0;
				for (const double value : scalars)
					if (std::isfinite(value))
						maxValue = std::max(maxValue, value);
				maxValue *= 1.05;
			}
			if (!(maxValue > minValue)) {
				minValue = 0.0;
				maxValue = 1.0;
			}
			std::vector<sofa::type::RGBAColor> colors;
			colors.reserve(scalars.size());
			const bool isNumericallyUndeformed =
				drawAutoRange && drawColorQuantity == "strainNorm" && maxValue <= 1.0e-8;
			for (const double value : scalars)
			{
				// Keep the shell visible at zero strain.  A fixed neutral color avoids
				// mapping floating-point noise over the full automatic color range.
				colors.push_back(isNumericallyUndeformed
					? sofa::type::RGBAColor(0.12f, 0.42f, 0.88f, static_cast<float>(drawOverlayAlpha))
					: energyColor(value, minValue, maxValue, drawOverlayAlpha));
			}

			auto *drawTool = vparams->drawTool();
			const auto stateLifeCycle = drawTool->makeStateLifeCycle();
			drawTool->setLightingEnabled(false);
			drawTool->drawQuads(points, colors);
			drawTool->setLightingEnabled(true);
		}
	}

	ExactStepCache buildExactStepCache(const std::vector<std::vector<Vec6d>> &q) const
	{
			ExactStepCache cache(nRods, std::vector<ExactSectionStep>(nSections));
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				const double Lk = sectionLength(rod, sec);
				cache[rod][sec].P = adjointExpSE3(q[rod][sec], -Lk);
				cache[rod][sec].Jloc = Lk * rightJacobianSE3(Lk * q[rod][sec]);
			}
		}
		return cache;
	}

	ExactPointCache buildExactPointStepCache(const std::vector<std::vector<Vec6d>> &q,
											 const std::vector<std::vector<Transform>> &starts) const
	{
		constexpr double a = 0.57735026918962576451;
		const std::array<double, 2> abscissae{-a, a};
		ExactPointCache cache(nRods, std::vector<ExactPointStep>(static_cast<std::size_t>(2 * nSections)));
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				const double Lk = sectionLength(rod, sec);
				for (std::size_t shIndex = 0; shIndex < abscissae.size(); ++shIndex) {
					const double s = 0.5 * Lk * (1.0 + abscissae[shIndex]);
					const std::size_t point = static_cast<std::size_t>(2 * sec) + shIndex;
					const Transform local = se3Exp(q[rod][sec], s);
					cache[rod][point].P = adjointSE3(inverseTransform(local));
					cache[rod][point].Jloc = s * rightJacobianSE3(s * q[rod][sec]);
					cache[rod][point].state.rod = rod;
					cache[rod][point].state.section = sec;
					cache[rod][point].state.s = s;
					cache[rod][point].state.xi = q[rod][sec];
					cache[rod][point].state.g = multiply(starts[rod][sec], local);
				}
			}
		}
		return cache;
	}

	std::vector<MatX6d> zetaTraceExactCompactRod(const std::vector<std::vector<Vec6d>> &q,
												 const unsigned int rod,
												 const ExactStepCache &exactSteps) const
	{
		SOFA_UNUSED(q);
		const Eigen::Index r = rodDofCount();
		MatX6d zetaStart = MatX6d::Zero(r, 6);
		std::vector<MatX6d> starts;
		starts.reserve(nSections);

		for (unsigned int sec = 0; sec < nSections; ++sec) {
			const Eigen::Index prefixRows = static_cast<Eigen::Index>(6 * (sec + 1));
			starts.push_back(zetaStart.topRows(prefixRows));
			const Mat6d &P = exactSteps[rod][sec].P;
			const Mat6d &Jloc = exactSteps[rod][sec].Jloc;
			MatX6d zetaEnd = zetaStart * P.transpose();
			addSectionDxiNT(zetaEnd, sec, Jloc, r);
			zetaStart = zetaEnd;
		}
		return starts;
	}

	RodCompactTraceCache buildRodCompactTraceCache(const std::vector<std::vector<Vec6d>> &q,
												   const ExactStepCache &exactSteps) const
	{
		RodCompactTraceCache cache(nRods);
		for (unsigned int rod = 0; rod < nRods; ++rod)
			cache[rod].exactStarts = zetaTraceExactCompactRod(q, rod, exactSteps);
		return cache;
	}

	ZetaFirst zetaExactCompactAtGauss(const std::vector<std::vector<Vec6d>> &q,
									  const unsigned int rod,
									  const GaussPoint &gp,
									  const Eigen::Index prefixRows,
									  const std::vector<MatX6d> &traceStarts,
									  const ExactPointCache &exactPointSteps) const
	{
		SOFA_UNUSED(q);
		const ExactPointStep &step = exactPointSteps[rod][gp.axialPoint];

		ZetaFirst out;
		out.zetaStart = traceStarts[gp.section];
		out.zeta = out.zetaStart * step.P.transpose();
		addSectionDxiNT(out.zeta, gp.section, step.Jloc, prefixRows);
		return out;
	}

	StripAssemblyContext buildStripContext(const unsigned int strip,
												   const RodCompactTraceCache &compactTraceCache) const
	{
		const StripTopologyContext &topo = stripTopologyCache[strip];
		StripAssemblyContext context;
		context.strip = strip;
		context.leftRod = topo.leftRod;
		context.rightRod = topo.rightRod;
		context.active = topo.active;
		context.m = topo.m;
		context.leftCompact = &compactTraceCache[topo.leftRod];
		context.rightCompact = &compactTraceCache[topo.rightRod];
		return context;
	}

	Mat12x jacobianXiAnalyticCompact(const std::vector<std::vector<Vec6d>> &q,
									 const std::vector<std::vector<Transform>> &starts,
									 const ExactPointCache &exactPointSteps,
									 const GaussPoint &gp,
									 const ShellState &state,
									 const StripAssemblyContext &context,
									 const Eigen::Index prefixRows) const
	{
		const auto &leftExactStarts = context.leftCompact->exactStarts;
		const auto &rightExactStarts = context.rightCompact->exactStarts;
		const ZetaFirst z0 = zetaExactCompactAtGauss(
				q, state.leftRod, gp, prefixRows, leftExactStarts, exactPointSteps);
		const ZetaFirst z1 = zetaExactCompactAtGauss(
				q, state.rightRod, gp, prefixRows, rightExactStarts, exactPointSteps);

		const Mat3d R0 = state.left.g.R;
		const Mat3d R1 = state.right.g.R;
		const Vec3d r0 = state.left.g.r;
		const Vec3d r1 = state.right.g.r;
		const Vec6d xi0 = state.left.xi;
		const Vec6d xi1 = state.right.xi;
		const Eigen::Index sectionBase = static_cast<Eigen::Index>(state.section * 6);
		Mat12x B = Mat12x::Zero(12, 2 * prefixRows);

		const auto setCurrentSectionDirection = [&](const Eigen::Index local, Vec3d &dk, Vec3d &dG) {
			dk.setZero();
			dG.setZero();
			const Eigen::Index offset = local - sectionBase;
			if (offset >= 0 && offset < 3)
				dk[static_cast<int>(offset)] = 1.0;
			else if (offset >= 3 && offset < 6)
				dG[static_cast<int>(offset - 3)] = 1.0;
		};

		const Vec3d k0 = xi0.template segment<3>(0);
		const Vec3d G0 = xi0.template segment<3>(3);
		const Vec3d k1 = xi1.template segment<3>(0);
		const Vec3d G1 = xi1.template segment<3>(3);

		if (strictTransverseSE3) {
			const Transform relative = multiply(inverseTransform(state.left.g), state.right.g);
			const Vec6d transverseLog = se3Log(relative);
			const Mat6d relativeInverseAdjoint = adjointSE3(inverseTransform(relative));
			const Mat6d logJacobianInverse = rightJacobianSE3(transverseLog).inverse();
			const Mat6d geodesicInverseAdjoint = adjointExpSE3(transverseLog, -state.lambda);
			const Mat6d geodesicJacobian = rightJacobianSE3(state.lambda * transverseLog);
			const Vec6d transverseLogX = logJacobianInverse * (xi1 - relativeInverseAdjoint * xi0);

			const auto fillStrictColumn = [&](const Eigen::Index col,
												 const Vec6d &endpoint0,
												 const Vec6d &endpoint1,
												 const Vec6d &dXi0,
												 const Vec6d &dXi1) {
				const Vec6d dRelative = endpoint1 - relativeInverseAdjoint * endpoint0;
				const Vec6d dTransverseLog = logJacobianInverse * dRelative;
				const Vec6d dRelativeAdjointXi0 = Cosserat::shell::adjointExpDirectionalActionSE3(
					transverseLog, -1.0, dTransverseLog, xi0);
				const Vec6d dJacobianTimesTransverseLogX = Cosserat::shell::rightJacobianDirectionalActionSE3(
					transverseLog, dTransverseLog, transverseLogX);
				const Vec6d dTransverseLogX = -logJacobianInverse * dJacobianTimesTransverseLogX
					+ logJacobianInverse * (dXi1 - dRelativeAdjointXi0 - relativeInverseAdjoint * dXi0);
				const Vec6d dGeodesicAdjointXi0 = Cosserat::shell::adjointExpDirectionalActionSE3(
					transverseLog, -state.lambda, dTransverseLog, xi0);
				const Vec6d dGeodesicJacobianTimes = Cosserat::shell::rightJacobianDirectionalActionSE3(
					state.lambda * transverseLog,
					state.lambda * dTransverseLog,
					state.lambda * transverseLogX);
				const Vec6d dXi1Geodesic = dGeodesicAdjointXi0
					+ geodesicInverseAdjoint * dXi0
					+ dGeodesicJacobianTimes
					+ geodesicJacobian * (state.lambda * dTransverseLogX);
				const Vec6d dXi2 = dTransverseLog / state.h;
				B.col(col) << dXi1Geodesic, dXi2;
			};

			for (Eigen::Index j = 0; j < prefixRows; ++j) {
				const Vec6d endpoint0 = z0.zeta.template block<1, 6>(j, 0).transpose();
				Vec6d dXi0 = Vec6d::Zero();
				Vec6d dXi1 = Vec6d::Zero();
				Vec3d dk0 = Vec3d::Zero();
				Vec3d dG0 = Vec3d::Zero();
				setCurrentSectionDirection(j, dk0, dG0);
				dXi0 << dk0, dG0;
				fillStrictColumn(j, endpoint0, Vec6d::Zero(), dXi0, dXi1);
			}
			for (Eigen::Index j = 0; j < prefixRows; ++j) {
				const Vec6d endpoint1 = z1.zeta.template block<1, 6>(j, 0).transpose();
				Vec6d dXi0 = Vec6d::Zero();
				Vec6d dXi1 = Vec6d::Zero();
				Vec3d dk1 = Vec3d::Zero();
				Vec3d dG1 = Vec3d::Zero();
				setCurrentSectionDirection(j, dk1, dG1);
				dXi1 << dk1, dG1;
				fillStrictColumn(prefixRows + j, Vec6d::Zero(), endpoint1, dXi0, dXi1);
			}
			return B;
		}

		const Mat3d C = R0.transpose() * R1;
		const Vec3d theta = so3Log(C);
		const Vec3d lambdaTheta = state.lambda * theta;
		const Mat3d Arot = so3Exp(lambdaTheta);
		const Mat3d At = Arot.transpose();
		const Mat3d P = so3RightJacobianInv(theta);
		const Mat3d Jlam = so3RightJacobian(lambdaTheta);
		const SO3RightJacobianDerivativeCache dPCache = makeSO3RightJacobianDerivativeCache(theta);
		const SO3RightJacobianDerivativeCache dJlamCache = makeSO3RightJacobianDerivativeCache(lambdaTheta);
		const Mat3d Ct = C.transpose();
		const Vec3d relKappa = k1 - Ct * k0;
		const Vec3d relKappaTheta = P * relKappa;
		const Vec3d mvec = (1.0 - state.lambda) * G0 + state.lambda * (C * G1);
		const Vec3d nvec = R0.transpose() * (r1 - r0) / state.h;
		const Vec3d R0tDr = R0.transpose() * (r1 - r0);
		const Vec3d Ctk0 = Ct * k0;
		const Vec3d Atk0 = At * k0;
		const Vec3d Atmvec = At * mvec;
		const Vec3d Atnvec = At * nvec;
		const double invH = 1.0 / state.h;
		const Vec3d zero = Vec3d::Zero();

		const auto fillColumn = [&](const Eigen::Index col,
									const Vec3d &omega0,
									const Vec3d &rho0,
									const Vec3d &omega1,
									const Vec3d &rho1,
									const Vec3d &dk0,
									const Vec3d &dG0,
									const Vec3d &dk1,
									const Vec3d &dG1) {
			const Vec3d c = omega1 - Ct * omega0;
			const Vec3d dtheta = P * c;
				const Vec3d lambdaDtheta = state.lambda * dtheta;
				Vec3d eta = Vec3d::Zero();
				if (!isExactlyZero(lambdaDtheta))
					eta.noalias() = Jlam * lambdaDtheta;
				const Mat3d dP = dRightJacobianInvSO3Cached(dPCache, dtheta);
				const Mat3d dJlam = dRightJacobianSO3Cached(dJlamCache, lambdaDtheta);
				const Vec3d dRelKappa = dk1 + c.cross(Ctk0) - Ct * dk0;

				const Vec3d deltaKappa1 = -eta.cross(Atk0)
										+ At * dk0
										+ state.lambda
										* (dJlam * relKappaTheta
										   + Jlam * (dP * relKappa + P * dRelKappa));
			const Vec3d dm = (1.0 - state.lambda) * dG0
							+ state.lambda * (C * c.cross(G1) + C * dG1);
			const Vec3d deltaGamma1 = -eta.cross(Atmvec) + At * dm;
			const Vec3d deltaKappa2 = invH * dtheta;
			const Vec3d dn = invH * (-omega0.cross(R0tDr) + C * rho1 - rho0);
			const Vec3d deltaGamma2 = -eta.cross(Atnvec) + At * dn;

			B.col(col) << deltaKappa1, deltaGamma1, deltaKappa2, deltaGamma2;
		};

		for (Eigen::Index j = 0; j < prefixRows; ++j) {
			const Vec3d omega0 = z0.zeta.template block<1, 3>(j, 0).transpose();
			const Vec3d rho0 = z0.zeta.template block<1, 3>(j, 3).transpose();
			Vec3d dk0;
			Vec3d dG0;
			setCurrentSectionDirection(j, dk0, dG0);
			fillColumn(j, omega0, rho0, zero, zero, dk0, dG0, zero, zero);
		}

		for (Eigen::Index j = 0; j < prefixRows; ++j) {
			const Vec3d omega1 = z1.zeta.template block<1, 3>(j, 0).transpose();
			const Vec3d rho1 = z1.zeta.template block<1, 3>(j, 3).transpose();
			Vec3d dk1;
			Vec3d dG1;
			setCurrentSectionDirection(j, dk1, dG1);
			fillColumn(prefixRows + j, zero, zero, omega1, rho1, zero, zero, dk1, dG1);
		}
		(void)starts;
		return B;
	}

	Cache buildCacheSecond(const std::vector<std::vector<Vec6d>> &q,
						   const std::vector<std::vector<Transform>> &starts,
						   const ExactPointCache &exactPointSteps,
						   const GaussPoint &gp,
						   const ShellState &state,
						   const StripAssemblyContext &context,
						   const Vec12d &S) const
	{
		Cache cache;
		cache.S = S;
		const Eigen::Index prefixRows = static_cast<Eigen::Index>(6 * (gp.section + 1));
		cache.compactRows = prefixRows;
		cache.Bpcs = jacobianXiAnalyticCompact(q, starts, exactPointSteps, gp, state, context, prefixRows);
		return cache;
	}
