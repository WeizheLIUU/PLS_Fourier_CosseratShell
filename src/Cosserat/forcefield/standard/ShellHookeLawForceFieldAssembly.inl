	void configure(const ShellHookeLawForceField<DataTypes> &owner)
		{
			nRods = owner.d_nRods.getValue();
			nSections = owner.d_nSections.getValue();
			length = owner.d_length.getValue();
		radius = owner.d_radius.getValue();
		width = owner.d_width.getValue();
		geometryMode = owner.d_geometryMode.getValue();
		closed = owner.d_closed.getValue() && !Cosserat::shell::isPlateGeometry(geometryMode);
		const auto &basePosData = owner.d_basePositions.getValue();
		basePositions.assign(basePosData.begin(), basePosData.end());
		const auto &baseRotationData = owner.d_baseRotations.getValue();
		std::vector<double> baseRotations(baseRotationData.begin(), baseRotationData.end());
		parallelAssembly = owner.d_parallelAssembly.getValue();
		parallelAssemblyThreads = owner.d_parallelAssemblyThreads.getValue();
		parallelAssemblyMinGaussPoints = owner.d_parallelAssemblyMinGaussPoints.getValue();
		drawStrainEnergy = owner.d_drawStrainEnergy.getValue();
		drawColorQuantity = owner.d_drawColorQuantity.getValue();
		drawAutoRange = owner.d_drawAutoRange.getValue();
		drawEnergyMin = owner.d_drawEnergyMin.getValue();
		drawEnergyMax = owner.d_drawEnergyMax.getValue();
		drawOverlayAlpha = owner.d_drawOverlayAlpha.getValue();
		drawSamplesPerSection = std::max(1u, owner.d_drawSamplesPerSection.getValue());
		drawSamplesPerStrip = std::max(1u, owner.d_drawSamplesPerStrip.getValue());
		H = makeShellMaterialMatrix(owner.d_youngModulus.getValue(),
									owner.d_poissonRatio.getValue(),
									owner.d_shellThickness.getValue(),
									owner.d_shearCorrection.getValue(),
									owner.d_drillingCorrection.getValue(),
									owner.d_constitutiveModel.getValue());
		const auto axial = Cosserat::shell::makeRodAxialDiscretization(
			nRods, nSections, length, owner.d_rodLengths.getValue());
		rodLengths = axial.lengths;
		rodXNodes = axial.nodes;
		rodBases = Cosserat::shell::makeRodReferenceBases(
			nRods, radius, width, basePositions, baseRotations, geometryMode, closed);

		buildStripMaterialMatrices();
		buildStripTopologyCache();
		buildGaussPoints();
		invalidateCache();
	}

	double sectionLength(const unsigned int rod, const unsigned int sec) const
	{
		const auto &nodes = rodXNodes[std::min<unsigned int>(rod, nRods - 1)];
		return nodes[sec + 1] - nodes[sec];
	}

	double rodLength(const unsigned int rod) const
	{
		const auto &nodes = rodXNodes[std::min<unsigned int>(rod, nRods - 1)];
		return nodes.back() - nodes.front();
	}

	void buildStripMaterialMatrices()
	{
		stripMaterialH.clear();
		stripMaterialH.reserve(stripCount());
		for (unsigned int strip = 0; strip < stripCount(); ++strip)
			stripMaterialH.push_back(H);
	}

	void buildStripTopologyCache()
	{
		stripTopologyCache.clear();
		stripTopologyCache.reserve(stripCount());
		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			const auto [left, right] = stripPair(strip);
			StripTopologyContext topo;
			topo.leftRod = left;
			topo.rightRod = right;
			stripTopologyCache.push_back(std::move(topo));
		}
	}

	const Mat12d &materialMatrixForStrip(const unsigned int strip) const
	{
		if (strip < stripMaterialH.size())
			return stripMaterialH[strip];
		return H;
	}

		void buildReference(const VecCoord &rest, const std::vector<Transform> &referenceBases)
		{
			referenceXi.clear();
			referenceRest = rest;
			invalidateCache();
			if (rest.size() != stateEntryCount() || referenceBases.size() != nRods)
				return;
			referenceXi.reserve(gaussPoints.size());
				const auto q = toSectionStrains(rest, nRods, nSections);
				const auto exact = buildExactKinematicsCache(q, referenceBases);
				const auto transversePairs = buildTransversePairCache(exact.points);
				for (auto &gp : gaussPoints) {
					gp.parameterToMaterial.setIdentity();
					const ShellState parametric = shellStrain(transversePairs, gp);
					const auto metric = Cosserat::shell::shellReferenceMetric(
						parametric.g, parametric.xi1, parametric.xi2);
					if (!metric.valid) {
						gp.weight = 0.0;
						referenceXi.push_back(parametric.Xi);
						continue;
					}
					gp.parameterToMaterial = metric.parameterToMaterial;
					gp.weight = metric.areaJacobian
						/ (4.0 * static_cast<double>(nSections));
					referenceXi.push_back(shellStrain(transversePairs, gp).Xi);
				}
	}

		void invalidateCache()
		{
			assemblyCacheValid = false;
			assemblyCacheHasTangent = false;
			assemblyCacheBaseTerms = false;
			assemblyCacheBaseTangent = false;
			assemblyCacheX.clear();
			assemblyCache = AssemblyResult();
		}

		std::vector<Transform> currentRodBases(const ShellHookeLawForceField<DataTypes> &owner,
											   const bool useLinkedBaseStates) const
		{
			return Cosserat::shell::readLinkedRodBases(owner.l_baseFrameStates, rodBases, nRods, useLinkedBaseStates);
		}

	bool hasPerRodBaseForceState(const ShellHookeLawForceField<DataTypes> &owner) const
	{
		return Cosserat::shell::hasIndependentRodBaseStates(owner.l_baseFrameStates, nRods);
	}

	bool shouldAssembleBaseTerms(const ShellHookeLawForceField<DataTypes> &owner) const
	{
		return owner.d_assembleBaseFrameForces.getValue()
			&& owner.d_useBaseFrameStatesInAssembly.getValue()
			&& owner.d_baseFrameStatesAreIndependent.getValue()
			&& hasPerRodBaseForceState(owner);
	}

	bool shouldAssembleBaseTangent(const ShellHookeLawForceField<DataTypes> &owner) const
	{
		return shouldAssembleBaseTerms(owner)
			&& owner.d_assembleBaseFrameTangent.getValue();
	}

		const AssemblyResult &assembleCached(const VecCoord &x,
											 const bool needTangent,
											 const ShellHookeLawForceField<DataTypes> &owner)
			{
				const std::vector<Transform> bases = currentRodBases(
						owner, owner.d_useBaseFrameStatesInAssembly.getValue());
				const bool needBaseTerms = shouldAssembleBaseTerms(owner);
				const bool needBaseTangent = needTangent && shouldAssembleBaseTangent(owner);
				const bool cacheUsable = assemblyCacheValid
							  && Cosserat::shell::sameVec6Coordinates(assemblyCacheX, x)
							  && Cosserat::shell::sameTransforms(assemblyCacheBases, bases)
								  && assemblyCacheBaseTerms == needBaseTerms
								  && assemblyCacheBaseTangent == needBaseTangent
								  && (!needTangent || assemblyCacheHasTangent);
				if (!cacheUsable) {
					assemblyCache = assemble(x, bases, needTangent, needBaseTerms, needBaseTangent);
					assemblyCacheX = x;
					assemblyCacheBases = bases;
					assemblyCacheValid = true;
					assemblyCacheHasTangent = needTangent;
					assemblyCacheBaseTerms = needBaseTerms;
					assemblyCacheBaseTangent = needBaseTangent;
			}
			return assemblyCache;
		}

	struct ExactSectionStep {
		Mat6d P = Mat6d::Identity();
		Mat6d Jloc = Mat6d::Identity();
	};

	using ExactStepCache = std::vector<std::vector<ExactSectionStep>>;

	struct ExactPointStep {
		Mat6d P = Mat6d::Identity();
		Mat6d Jloc = Mat6d::Identity();
		RodState state;
	};

	using ExactPointCache = std::vector<std::vector<ExactPointStep>>;

	struct ExactKinematicsCache {
		ExactStepCache sections;
		ExactPointCache points;
	};

	struct RodCompactTrace {
		std::vector<MatX6d> exactStarts;
		std::vector<MatX6d> exactPoints;
	};

	using RodCompactTraceCache = std::vector<RodCompactTrace>;
	using TransversePairCache = std::vector<std::vector<TransversePairState>>;

	struct StripAssemblyContext {
		unsigned int strip = 0;
		unsigned int leftRod = 0;
		unsigned int rightRod = 0;
		const RodCompactTrace *leftCompact = nullptr;
		const RodCompactTrace *rightCompact = nullptr;
	};

		AssemblyResult assemble(const VecCoord &x,
								const std::vector<Transform> &bases,
								const bool needTangent,
								const bool needBaseTerms,
								const bool needBaseTangent) const
		{
		AssemblyResult result = makeEmptyAssembly(needTangent, needBaseTerms, needBaseTangent);

			const auto q = toSectionStrains(x, nRods, nSections);
		const ExactKinematicsCache exact = buildExactKinematicsCache(q, bases);
		const RodCompactTraceCache compactTraceCache = buildRodCompactTraceCache(exact);
		const TransversePairCache transversePairs = buildTransversePairCache(exact.points);
		std::vector<StripAssemblyContext> stripContexts;
		stripContexts.reserve(stripCount());
		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			stripContexts.push_back(buildStripContext(strip, compactTraceCache));
		}

		if (shouldUseParallelAssembly(needTangent)) {
					result = assembleParallel(transversePairs, stripContexts,
										  needTangent, needBaseTerms, needBaseTangent, bases);
				} else {
					addGaussRange(result, transversePairs, stripContexts,
								  needTangent, needBaseTerms, needBaseTangent, bases, 0, gaussPoints.size());
		}
				return result;
			}

private:
	using SectionStrains = std::vector<std::vector<Vec6d>>;
	using StartPoses = std::vector<std::vector<Transform>>;

	struct Cache {
		Vec12d S = Vec12d::Zero();
		Mat12d materialH = Mat12d::Zero();
		Mat12x Bpcs;
		Eigen::Index compactRows = 0;
	};

	AssemblyResult makeEmptyAssembly(const bool needTangent,
									 const bool needBaseTerms = false,
									 const bool needBaseTangent = false,
									 const bool lazyTangentBlocks = false) const
	{
		AssemblyResult result;
		const Eigen::Index n = static_cast<Eigen::Index>(qSize());
		result.force = Eigen::VectorXd::Zero(n);
		result.hasBaseTerms = needBaseTerms;
		if (needBaseTerms) {
			const Eigen::Index b = static_cast<Eigen::Index>(baseDofCount());
			result.baseForce = Eigen::VectorXd::Zero(b);
			if (needTangent && needBaseTangent) {
				if (lazyTangentBlocks) {
					result.baseTangentBlocks = std::make_shared<BaseTangentBlocks>();
					const std::size_t pairCount = static_cast<std::size_t>(nRods) * nRods;
					result.baseTangentBlocks->qBase.resize(pairCount);
					result.baseTangentBlocks->base.assign(pairCount, Mat6d::Zero());
					result.baseTangentBlocks->baseUsed.assign(pairCount, false);
				} else {
					result.qBaseTangent = MatXd::Zero(n, b);
					result.baseQTangent = MatXd::Zero(b, n);
					result.baseTangent = MatXd::Zero(b, b);
				}
			}
		}
		const std::size_t cellCount = static_cast<std::size_t>(stripCount()) * nSections;
		result.cellEnergyDensity.assign(cellCount, 0.0);
		result.cellStrainNorm.assign(cellCount, 0.0);
		result.cellMeasure.assign(cellCount, 0.0);
		if (needTangent)
			result.tangentBlocks = std::make_shared<TangentBlocks>(
				makeEmptyTangentBlocks(lazyTangentBlocks));
		return result;
	}

		bool shouldUseParallelAssembly(const bool needTangent) const
		{
			SOFA_UNUSED(needTangent);
			return parallelAssembly
				&& gaussPoints.size() >= static_cast<std::size_t>(parallelAssemblyMinGaussPoints)
				&& assemblyThreadCount() > 1;
		}

		unsigned int assemblyThreadCount() const
		{
			const unsigned int hardware = std::max(1u, std::thread::hardware_concurrency());
			const unsigned int autoThreads = hardware;
			const unsigned int requested = parallelAssemblyThreads == 0
										   ? autoThreads
										   : parallelAssemblyThreads;
			return std::max(1u, std::min<unsigned int>(requested, static_cast<unsigned int>(gaussPoints.size())));
		}

	void addGaussContribution(AssemblyResult &result,
								  const TransversePairCache &transversePairs,
							  const std::vector<StripAssemblyContext> &stripContexts,
							  const bool needTangent,
								  const bool needBaseTerms,
								  const bool needBaseTangent,
								  const std::vector<Transform> &bases,
								  const std::size_t gpIndex) const
		{
			const auto &gp = gaussPoints[gpIndex];
		const ShellState state = shellStrain(transversePairs, gp);
		const Vec12d xiRef = gpIndex < referenceXi.size() ? referenceXi[gpIndex] : Vec12d::Zero();
		const Vec12d delta = state.Xi - xiRef;
		const Mat12d &Hg = materialMatrixForStrip(gp.strip);
		const Vec12d S = Hg * delta;
		const double energyDensity = 0.5 * delta.dot(S);
		result.energy += gp.weight * energyDensity;
		const std::size_t cellIndex = static_cast<std::size_t>(gp.strip) * nSections + gp.section;
		if (cellIndex < result.cellEnergyDensity.size()) {
			result.cellEnergyDensity[cellIndex] += gp.weight * energyDensity;
			result.cellStrainNorm[cellIndex] += gp.weight * delta.norm();
			result.cellMeasure[cellIndex] += gp.weight;
		}

		const auto &context = stripContexts[gp.strip];
		if (needTangent) {
				Cache cache = buildCacheSecond(gp, state, context, S);
			cache.materialH = Hg;
			addForceAndTangent(result, gp.weight, context, cache);
				if (needBaseTerms && needBaseTangent)
					addBaseForceAndTangent(result, gp, context, cache, state, bases, Hg);
				else if (needBaseTerms)
					addBaseForceOnly(result, gp, context, state, bases, S);
		} else {
				Cache cache = buildCacheSecond(gp, state, context, S);
			cache.materialH = Hg;
			addCompactForce(result, gp.weight, context, cache);
			if (needBaseTerms)
				addBaseForceOnly(result, gp, context, state, bases, S);
		}
	}

	void addGaussRange(AssemblyResult &result,
						   const TransversePairCache &transversePairs,
					   const std::vector<StripAssemblyContext> &stripContexts,
					   const bool needTangent,
					   const bool needBaseTerms,
					   const bool needBaseTangent,
					   const std::vector<Transform> &bases,
					   const std::size_t begin,
					   const std::size_t end) const
	{
		for (std::size_t gpIndex = begin; gpIndex < end; ++gpIndex)
			addGaussContribution(result, transversePairs, stripContexts,
								 needTangent, needBaseTerms, needBaseTangent, bases, gpIndex);
	}

			AssemblyResult assembleParallel(const TransversePairCache &transversePairs,
										const std::vector<StripAssemblyContext> &stripContexts,
										const bool needTangent,
										const bool needBaseTerms,
										const bool needBaseTangent,
										const std::vector<Transform> &bases) const
		{
			const unsigned int threadCount = assemblyThreadCount();
			const std::size_t n = gaussPoints.size();
			const std::size_t chunkSize = (n + threadCount - 1) / threadCount;
			std::vector<std::future<AssemblyResult>> futures;
			futures.reserve(threadCount);

			for (std::size_t begin = 0; begin < n; begin += chunkSize) {
				const std::size_t end = std::min(n, begin + chunkSize);
				futures.emplace_back(std::async(std::launch::async,
						[this, &transversePairs, &stripContexts,
						 &bases, needTangent, needBaseTerms,
					 needBaseTangent, begin, end]() {
						AssemblyResult local = makeEmptyAssembly(
							needTangent, needBaseTerms, needBaseTangent, true);
							addGaussRange(local, transversePairs, stripContexts,
										  needTangent, needBaseTerms, needBaseTangent, bases, begin, end);
						return local;
					}));
			}

			AssemblyResult result = makeEmptyAssembly(needTangent, needBaseTerms, needBaseTangent);
			for (auto &future : futures) {
				AssemblyResult local = future.get();
				result.force.noalias() += local.force;
				if (result.hasBaseTerms && local.hasBaseTerms) {
					result.baseForce.noalias() += local.baseForce;
					if (needTangent && needBaseTangent) {
						if (local.baseTangentBlocks)
							mergeBaseTangentBlocks(result, *local.baseTangentBlocks);
						else {
							result.qBaseTangent.noalias() += local.qBaseTangent;
							result.baseQTangent.noalias() += local.baseQTangent;
							result.baseTangent.noalias() += local.baseTangent;
						}
					}
				}
				if (needTangent && result.tangentBlocks && local.tangentBlocks)
					mergeTangentBlocks(*result.tangentBlocks, *local.tangentBlocks);
				result.energy += local.energy;
				for (std::size_t i = 0; i < result.cellEnergyDensity.size()
					 && i < local.cellEnergyDensity.size()
					 && i < result.cellStrainNorm.size()
					 && i < local.cellStrainNorm.size()
					 && i < result.cellMeasure.size()
					 && i < local.cellMeasure.size(); ++i) {
					result.cellEnergyDensity[i] += local.cellEnergyDensity[i];
					result.cellStrainNorm[i] += local.cellStrainNorm[i];
					result.cellMeasure[i] += local.cellMeasure[i];
				}
			}
			return result;
		}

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
				for (std::size_t shIndex = 0; shIndex < abscissae.size(); ++shIndex) {
					const double sh = abscissae[shIndex];
					for (const double th : abscissae) {
						const double alpha = 0.5 * (1.0 + sh);
						const double s = alpha * Lk;
						const double y = 0.5 * h * (1.0 + th);
						GaussPoint gp;
						gp.strip = strip;
						gp.section = sec;
						gp.axialPoint = 2u * sec + static_cast<unsigned int>(shIndex);
						gp.x = (static_cast<double>(sec) + alpha) / static_cast<double>(nSections);
						gp.s = s;
						gp.alpha = alpha;
						gp.y = y;
						gp.h = h;
						gp.lambda = y / h;
						gp.weight = Lk * h / 4.0;
						gaussPoints.push_back(gp);
					}
				}
			}
		}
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

	TransversePairState transversePairFromRods(const unsigned int strip,
											 const RodState &left,
											 const RodState &right) const
	{
		TransversePairState pair;
		pair.strip = strip;
		const StripTopologyContext &topo = stripTopologyCache[strip];
		pair.leftRod = topo.leftRod;
		pair.rightRod = topo.rightRod;
		pair.left = left;
		pair.right = right;
		pair.relative = multiply(inverseTransform(left.g), right.g);
		pair.transverseLog = se3Log(pair.relative);
		pair.relativeInverseAdjoint = adjointSE3(inverseTransform(pair.relative));
		pair.logJacobianInverse = rightJacobianSE3(pair.transverseLog).inverse();
		const Vec6d leftXiU = rodLength(pair.leftRod) * left.xi;
		const Vec6d rightXiU = rodLength(pair.rightRod) * right.xi;
		pair.transverseLogX = pair.logJacobianInverse
			* (rightXiU - pair.relativeInverseAdjoint * leftXiU);
		pair.relativeAdjointDerivative = Cosserat::shell::adjointExpDirectionalMapSE3(
			pair.transverseLog, -1.0, leftXiU);
		pair.logJacobianDerivative = Cosserat::shell::rightJacobianDirectionalMapSE3(
			pair.transverseLog, pair.transverseLogX);
		return pair;
	}

	TransversePairCache buildTransversePairCache(const ExactPointCache &exactPointSteps) const
	{
		TransversePairCache cache(stripCount(), std::vector<TransversePairState>(2 * nSections));
		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			const StripTopologyContext &topo = stripTopologyCache[strip];
			for (unsigned int point = 0; point < 2 * nSections; ++point) {
				cache[strip][point] = transversePairFromRods(
					strip,
					exactPointSteps[topo.leftRod][point].state,
					exactPointSteps[topo.rightRod][point].state);
			}
		}
		return cache;
	}

	ShellState shellStateFromPair(const GaussPoint &gp,
								 const TransversePairState &pair) const
	{
		ShellState state;
		state.strip = pair.strip;
		state.leftRod = pair.leftRod;
		state.rightRod = pair.rightRod;
		state.left = pair.left;
		state.right = pair.right;
		state.section = gp.section;
		state.s = gp.s;
		state.h = gp.h;
		state.lambda = gp.lambda;
		state.relative = pair.relative;
		state.transverseLog = pair.transverseLog;
		state.relativeInverseAdjoint = pair.relativeInverseAdjoint;
		state.logJacobianInverse = pair.logJacobianInverse;
		state.relativeAdjointDerivative = pair.relativeAdjointDerivative;
		state.logJacobianDerivative = pair.logJacobianDerivative;
		state.transverseLogX = pair.transverseLogX;

		const Transform transverseStep = se3Exp(state.transverseLog, state.lambda);
		state.g = multiply(state.left.g, transverseStep);
		state.geodesicInverseAdjoint = adjointSE3(inverseTransform(transverseStep));
		state.geodesicJacobian = rightJacobianSE3(state.lambda * state.transverseLog);
		const Vec6d leftXiU = rodLength(state.leftRod) * state.left.xi;
		state.geodesicAdjointDerivative = Cosserat::shell::adjointExpDirectionalMapSE3(
			state.transverseLog, -state.lambda, leftXiU);
		state.geodesicJacobianDerivative = Cosserat::shell::rightJacobianDirectionalMapSE3(
			state.lambda * state.transverseLog, state.lambda * state.transverseLogX);
		state.xi1 = state.geodesicInverseAdjoint * leftXiU
			+ state.geodesicJacobian * (state.lambda * state.transverseLogX);
		state.xi2 = state.transverseLog;
		state.Xi << state.xi1, state.xi2;
		state.Xi = gp.parameterToMaterial * state.Xi;
		state.xi1 = state.Xi.template head<6>();
		state.xi2 = state.Xi.template tail<6>();
		return state;
	}

	ShellState shellStateFromRods(const GaussPoint &gp,
								 const RodState &left,
								 const RodState &right) const
	{
		return shellStateFromPair(gp, transversePairFromRods(gp.strip, left, right));
	}

	ShellState shellStrain(const TransversePairCache &transversePairs,
						   const GaussPoint &gp) const
	{
		return shellStateFromPair(gp, transversePairs[gp.strip][gp.axialPoint]);
	}

	ShellState shellStrainAt(const SectionStrains &q,
							 const StartPoses &starts,
							 const unsigned int strip,
							 const double u,
							 const double lambda) const
	{
		GaussPoint gp;
		gp.strip = strip;
		const double scaled = std::clamp(u, 0.0, 1.0) * static_cast<double>(nSections);
		const unsigned int section = std::min<unsigned int>(nSections - 1, static_cast<unsigned int>(scaled));
		const double alpha = std::min(1.0, std::max(0.0, scaled - static_cast<double>(section)));
		gp.section = section;
		gp.x = u;
		gp.alpha = alpha;
		gp.s = alpha * 0.5 * (sectionLength(stripTopologyCache[strip].leftRod, section)
							   + sectionLength(stripTopologyCache[strip].rightRod, section));
		gp.h = stripWidth(strip);
		gp.lambda = lambda;

		const StripTopologyContext &topo = stripTopologyCache[strip];
		return shellStateFromRods(
			gp,
			rodStateAtSectionS(q, starts, topo.leftRod, section,
				alpha * sectionLength(topo.leftRod, section)),
			rodStateAtSectionS(q, starts, topo.rightRod, section,
				alpha * sectionLength(topo.rightRod, section)));
	}
